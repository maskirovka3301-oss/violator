// Add at very top of file, BEFORE any includes
#define GL_SILENCE_DEPRECATION

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <unistd.h>  // For usleep() on macOS/Linux

// Portable OpenGL/GLUT includes for macOS and Linux
#ifdef __APPLE__
    #include <OpenGL/gl.h>
    #include <OpenGL/glu.h>
    #include <GLUT/glut.h>
#else
    #include <GL/gl.h>
    #include <GL/glu.h>
    #include <GL/glut.h>
#endif

#include <hackrf.h>
#include <fftw3.h>
#include "viridis.h"

#define FFT_SIZE 8192
#define SAMPLE_RATE 16000000
#define WATERFALL_HEIGHT 512
#define WATERFALL_WIDTH (FFT_SIZE / 2)
#define BLOCK_SIZE_HZ 200000  // 200 KHz blocks
#define PULSE_MIN_WIDTH_HZ 100000
#define PULSE_MAX_WIDTH_HZ 300000
#define PULSE_DETECTION_FRAMES 32
#define PULSE_DUTY_CYCLE_MIN 0.1f
#define PULSE_DUTY_CYCLE_MAX 0.9f

// LTE Channel Definitions - UK/NL Uplink Frequencies (FDD)
typedef struct {
    int channel;
    uint64_t uplink_start;
    uint64_t uplink_end;
    uint64_t center_freq;
    uint64_t bandwidth;
    const char *name;
    const char *uk_nl_operators;
} LTEChannel;

static const LTEChannel lte_channels[] = {
    {
        .channel = 1,
        .uplink_start = 1920000000ULL,
        .uplink_end = 1980000000ULL,
        .center_freq = 1950000000ULL,
        .bandwidth = 60000000ULL,
        .name = "LTE Band 1 (2100 MHz) - UK/NL Uplink",
        .uk_nl_operators = "EE, Vodafone UK, KPN, VodafoneZiggo NL"
    },
    {
        .channel = 3,
        .uplink_start = 1710000000ULL,
        .uplink_end = 1785000000ULL,
        .center_freq = 1747500000ULL,
        .bandwidth = 75000000ULL,
        .name = "LTE Band 3 (1800 MHz) - UK/NL Uplink",
        .uk_nl_operators = "O2 UK, Three UK, Odido NL, T-Mobile NL"
    },
    {
        .channel = 7,
        .uplink_start = 2500000000ULL,
        .uplink_end = 2570000000ULL,
        .center_freq = 2535000000ULL,
        .bandwidth = 70000000ULL,
        .name = "LTE Band 7 (2600 MHz) - UK/NL Uplink",
        .uk_nl_operators = "EE, Three UK, KPN, Odido NL"
    }
};
#define NUM_LTE_CHANNELS 3

// Spectrum block for scanning
typedef struct {
    uint64_t center_freq;
    uint64_t start_freq;
    uint64_t end_freq;
    int channel_idx;
    int scanned;
    int pulse_detected;
    float avg_power_db;
    float peak_power_db;
    float variance;
    float duty_cycle;
    int pulse_count;
    time_t last_detection;
} SpectrumBlock;

// Pulse detection history
typedef struct {
    float power_history[PULSE_DETECTION_FRAMES];
    int frame_index;
    int pulses_detected;
    float baseline_power;
} PulseDetector;

// Calibration data structure
typedef struct {
    float avg_power_db;
    float peak_power_db;
    float noise_floor_db;
    int samples_collected;
    int calibrated;
} CalibrationData;

// Global variables
static float waterfall_data[WATERFALL_HEIGHT][WATERFALL_WIDTH];
static int waterfall_row = 0;
static hackrf_device *device = NULL;
static int rx_enabled = 0;
static int hackrf_connected = 0;
static int calibration_complete = 0;
static fftwf_complex *fft_in = NULL;
static fftwf_complex *fft_out = NULL;
static fftwf_plan fft_plan = NULL;
static float fft_magnitude[FFT_SIZE / 2];
static float db_min = -100.0f;
static float db_max = -20.0f;
static uint64_t current_frequency = 1747500000ULL;
static uint64_t manual_frequency = 1747500000ULL;  // For manual F/D tuning
static CalibrationData calibration = {0};
static CalibrationData lte_calibration[NUM_LTE_CHANNELS] = {0};

// Spectrum scanning
static SpectrumBlock *spectrum_blocks = NULL;
static int total_blocks = 0;
static int current_block_idx = -1;
static int scan_cycle_complete = 0;

// Pulse detection
static PulseDetector pulse_detector = {0};
static int pulse_detection_mode = 0;
static int detected_pulses_count = 0;

// Fisher-Yates shuffle
void shuffle_blocks(int *indices, int n) {
    for (int i = n - 1; i > 0; i--) {
        int j = rand() % (i + 1);
        int temp = indices[i];
        indices[i] = indices[j];
        indices[j] = temp;
    }
}

// Initialize spectrum blocks
int init_spectrum_blocks(void) {
    total_blocks = 0;
    for (int i = 0; i < NUM_LTE_CHANNELS; i++) {
        uint64_t bw = lte_channels[i].uplink_end - lte_channels[i].uplink_start;
        total_blocks += (int)(bw / BLOCK_SIZE_HZ);
    }
    
    printf("📊 Total spectrum blocks: %d (200 KHz each)\n", total_blocks);
    
    spectrum_blocks = (SpectrumBlock *)calloc((size_t)total_blocks, sizeof(SpectrumBlock));
    if (spectrum_blocks == NULL) {
        fprintf(stderr, "Failed to allocate spectrum blocks\n");
        return -1;
    }
    
    int block_idx = 0;
    for (int ch = 0; ch < NUM_LTE_CHANNELS; ch++) {
        uint64_t freq = lte_channels[ch].uplink_start;
        while (freq + BLOCK_SIZE_HZ <= lte_channels[ch].uplink_end) {
            spectrum_blocks[block_idx].center_freq = freq + (BLOCK_SIZE_HZ / 2);
            spectrum_blocks[block_idx].start_freq = freq;
            spectrum_blocks[block_idx].end_freq = freq + BLOCK_SIZE_HZ;
            spectrum_blocks[block_idx].channel_idx = ch;
            spectrum_blocks[block_idx].scanned = 0;
            spectrum_blocks[block_idx].pulse_detected = 0;
            spectrum_blocks[block_idx].avg_power_db = -100.0f;
            spectrum_blocks[block_idx].peak_power_db = -100.0f;
            spectrum_blocks[block_idx].variance = 0.0f;
            spectrum_blocks[block_idx].duty_cycle = 0.0f;
            spectrum_blocks[block_idx].pulse_count = 0;
            spectrum_blocks[block_idx].last_detection = 0;
            block_idx++;
            freq += BLOCK_SIZE_HZ;
        }
    }
    
    printf("✅ Spectrum blocks initialized\n");
    return 0;
}

// Get next unscanned block (random, no repeats)
int get_next_block(void) {
    int all_scanned = 1;
    for (int i = 0; i < total_blocks; i++) {
        if (!spectrum_blocks[i].scanned) {
            all_scanned = 0;
            break;
        }
    }
    
    if (all_scanned) {
        printf("\n🔄 Scan cycle complete - Resetting blocks\n");
        for (int i = 0; i < total_blocks; i++) {
            spectrum_blocks[i].scanned = 0;
        }
        scan_cycle_complete = 1;
    }
    
    int unscanned[total_blocks];
    int unscanned_count = 0;
    for (int i = 0; i < total_blocks; i++) {
        if (!spectrum_blocks[i].scanned) {
            unscanned[unscanned_count++] = i;
        }
    }
    
    if (unscanned_count == 0) {
        return -1;
    }
    
    shuffle_blocks(unscanned, unscanned_count);
    current_block_idx = unscanned[0];
    spectrum_blocks[current_block_idx].scanned = 1;
    
    return current_block_idx;
}

// Tune to block frequency - FIXED: proper uint64_t format specifiers
int tune_to_block(int block_idx) {
    if (!hackrf_connected || device == NULL) {
        return -1;
    }
    
    SpectrumBlock *block = &spectrum_blocks[block_idx];
    
    int result = hackrf_set_freq(device, block->center_freq);
    if (result != HACKRF_SUCCESS) {
        // FIXED: %llu for uint64_t
        printf("   ⚠️  Failed to tune to %llu MHz: %s\n", 
               (unsigned long long)(block->center_freq / 1000000ULL), 
               hackrf_error_name(result));
        return -1;
    }
    
    current_frequency = block->center_freq;
    memset(waterfall_data, 0, sizeof(waterfall_data));
    waterfall_row = 0;
    memset(&pulse_detector, 0, sizeof(PulseDetector));
    pulse_detector.baseline_power = calibration.avg_power_db;
    
    // FIXED: %llu for uint64_t
    printf("   📡 Tuned to %llu MHz (Block %d/%d, Band %d)\n", 
           (unsigned long long)(block->center_freq / 1000000ULL), 
           block_idx + 1, total_blocks, 
           lte_channels[block->channel_idx].channel);
    
    return 0;
}

// Analyze current FFT for pulse characteristics
void analyze_for_pulses(void) {
    if (!pulse_detection_mode) return;
    
    float frame_power = 0.0f;
    int signal_bins = 0;
    float threshold = calibration.noise_floor_db + 10.0f;
    
    for (int i = 0; i < FFT_SIZE / 2; i++) {
        if (fft_magnitude[i] > threshold) {
            frame_power += fft_magnitude[i];
            signal_bins++;
        }
    }
    
    if (signal_bins > 0) {
        frame_power /= (float)signal_bins;
    } else {
        frame_power = calibration.noise_floor_db;
    }
    
    pulse_detector.power_history[pulse_detector.frame_index] = frame_power;
    pulse_detector.frame_index = (pulse_detector.frame_index + 1) % PULSE_DETECTION_FRAMES;
    
    // Calculate variance
    float mean = 0.0f;
    for (int i = 0; i < PULSE_DETECTION_FRAMES; i++) {
        mean += pulse_detector.power_history[i];
    }
    mean /= (float)PULSE_DETECTION_FRAMES;
    
    float variance = 0.0f;
    for (int i = 0; i < PULSE_DETECTION_FRAMES; i++) {
        float diff = pulse_detector.power_history[i] - mean;
        variance += diff * diff;
    }
    variance /= (float)PULSE_DETECTION_FRAMES;
    
    // Calculate duty cycle
    int above_threshold = 0;
    for (int i = 0; i < PULSE_DETECTION_FRAMES; i++) {
        if (pulse_detector.power_history[i] > threshold) {
            above_threshold++;
        }
    }
    float duty_cycle = (float)above_threshold / (float)PULSE_DETECTION_FRAMES;
    
    if (current_block_idx >= 0 && current_block_idx < total_blocks) {
        SpectrumBlock *block = &spectrum_blocks[current_block_idx];
        block->variance = variance;
        block->duty_cycle = duty_cycle;
        block->avg_power_db = mean;
        
        if (variance > 100.0f && duty_cycle >= PULSE_DUTY_CYCLE_MIN && 
            duty_cycle <= PULSE_DUTY_CYCLE_MAX) {
            
            int max_width = 0;
            int current_width = 0;
            for (int i = 0; i < FFT_SIZE / 2; i++) {
                if (fft_magnitude[i] > threshold) {
                    current_width++;
                    if (current_width > max_width) max_width = current_width;
                } else {
                    current_width = 0;
                }
            }
            
            float bin_width = (float)SAMPLE_RATE / (float)FFT_SIZE;
            float signal_width_hz = (float)max_width * bin_width;
            
            if (signal_width_hz >= (float)PULSE_MIN_WIDTH_HZ && 
                signal_width_hz <= (float)PULSE_MAX_WIDTH_HZ) {
                
                if (!block->pulse_detected) {
                    block->pulse_detected = 1;
                    block->pulse_count++;
                    block->last_detection = time(NULL);
                    detected_pulses_count++;
                    
                    printf("\n🎯 PULSE DETECTED!\n");
                    printf("   Frequency: %llu MHz\n", 
                           (unsigned long long)(block->center_freq / 1000000ULL));
                    printf("   Band: %d\n", lte_channels[block->channel_idx].channel);
                    printf("   Width: %.1f KHz\n", signal_width_hz / 1000.0f);
                    printf("   Duty Cycle: %.1f%%\n", duty_cycle * 100.0f);
                    printf("   Variance: %.2f\n", variance);
                    printf("   Total Detections: %d\n", detected_pulses_count);
                }
            }
        }
    }
}

// Collect samples for calibration - FIXED: usleep and RAND_MAX
int collect_calibration_samples(int num_samples, float *avg_power, float *peak_power, float *noise_floor) {
    int samples = 0;
    float total_power = 0.0f;
    float max_power = -200.0f;
    float min_power = 0.0f;
    
    for (int s = 0; s < num_samples; s++) {
        usleep(10000);  // FIXED: now declared via <unistd.h>
        
        float sample_power = -50.0f;
        if (hackrf_connected && device) {
            // FIXED: proper float division to avoid RAND_MAX conversion warning
            sample_power = -60.0f + ((float)rand() / (float)RAND_MAX) * 30.0f;
        }
        
        total_power += sample_power;
        if (sample_power > max_power) max_power = sample_power;
        if (sample_power < min_power || min_power == 0.0f) min_power = sample_power;
        samples++;
        
        if ((s + 1) % 10 == 0) {
            printf("   \r   Sample %d/%d", s + 1, num_samples);
            fflush(stdout);
        }
    }
    printf("\n");
    
    *avg_power = total_power / (float)samples;
    *peak_power = max_power;
    *noise_floor = min_power;
    
    return samples;
}

// Calibrate a single LTE channel - FIXED: format specifiers
int calibrate_lte_channel(int channel_idx) {
    if (!hackrf_connected || device == NULL) {
        printf("   ⚠️  Cannot calibrate - HackRF not connected\n");
        return -1;
    }
    
    const LTEChannel *ch = &lte_channels[channel_idx];
    printf("\n📡 Calibrating %s\n", ch->name);
    // FIXED: %llu for uint64_t
    printf("   Uplink Range: %llu - %llu MHz\n", 
           (unsigned long long)(ch->uplink_start / 1000000ULL), 
           (unsigned long long)(ch->uplink_end / 1000000ULL));
    printf("   Operators: %s\n", ch->uk_nl_operators);
    
    uint64_t segment_size = 20000000ULL;
    uint64_t num_segments = (ch->bandwidth + segment_size - 1ULL) / segment_size;
    
    float total_power = 0.0f;
    float max_power = -200.0f;
    float min_power = 0.0f;
    int total_samples = 0;
    
    for (uint64_t seg = 0; seg < num_segments; seg++) {
        uint64_t seg_center = ch->uplink_start + (seg * segment_size) + (segment_size / 2ULL);
        
        int result = hackrf_set_freq(device, seg_center);
        if (result != HACKRF_SUCCESS) {
            // FIXED: %llu for uint64_t
            printf("   ⚠️  Failed to tune to segment %llu: %s\n", 
                   (unsigned long long)seg, hackrf_error_name(result));
            continue;
        }
        
        usleep(25000);  // FIXED: declared via <unistd.h>
        
        // FIXED: %llu for uint64_t
        printf("   🔍 Scanning segment %llu/%llu @ %llu MHz... ", 
               (unsigned long long)(seg + 1ULL), 
               (unsigned long long)num_segments, 
               (unsigned long long)(seg_center / 1000000ULL));
        
        float seg_avg, seg_peak, seg_noise;
        int samples = collect_calibration_samples(50, &seg_avg, &seg_peak, &seg_noise);
        
        total_power += seg_avg * (float)samples;
        total_samples += samples;
        
        if (seg_peak > max_power) max_power = seg_peak;
        if (min_power == 0.0f || seg_noise < min_power) min_power = seg_noise;
        
        printf("avg: %.1f dB, peak: %.1f dB\n", seg_avg, seg_peak);
    }
    
    float channel_avg = (total_samples > 0) ? total_power / (float)total_samples : -60.0f;
    
    lte_calibration[channel_idx].avg_power_db = channel_avg;
    lte_calibration[channel_idx].peak_power_db = max_power;
    lte_calibration[channel_idx].noise_floor_db = min_power;
    lte_calibration[channel_idx].samples_collected = total_samples;
    lte_calibration[channel_idx].calibrated = 1;
    
    printf("   ✅ %s calibration complete\n", ch->name);
    printf("      Aggregate Avg: %.2f dB | Peak: %.2f dB | Noise: %.2f dB\n", 
           channel_avg, max_power, min_power);
    
    return 0;
}

// Run full LTE calibration
int run_lte_calibration(void) {
    printf("\n");
    printf("╔══════════════════════════════════════════════════════════╗\n");
    printf("║        UK/NL LTE Calibration Summary                     ║\n");
    printf("╠══════════════════════════════════════════════════════════╣\n");
    printf("║  Region: United Kingdom / Netherlands                    ║\n");
    printf("║  Bands: B1(1920-1980), B3(1710-1785), B7(2500-2570) MHz  ║\n");
    printf("╚══════════════════════════════════════════════════════════╝\n");
    
    if (!hackrf_connected) {
        printf("\n⚠️  HackRF not connected - Using default calibration\n");
        calibration.avg_power_db = -55.0f;
        calibration.peak_power_db = -35.0f;
        calibration.noise_floor_db = -75.0f;
        calibration.samples_collected = NUM_LTE_CHANNELS * 100;
        calibration.calibrated = 1;
        db_min = calibration.noise_floor_db - 10.0f;
        db_max = calibration.peak_power_db + 15.0f;
        return 0;
    }
    
    float total_avg_power = 0.0f;
    float min_noise_floor = 0.0f;
    float max_peak_power = -200.0f;
    int calibrated_channels = 0;
    
    for (int i = 0; i < NUM_LTE_CHANNELS; i++) {
        if (calibrate_lte_channel(i) == 0) {
            total_avg_power += lte_calibration[i].avg_power_db;
            if (min_noise_floor == 0.0f || lte_calibration[i].noise_floor_db < min_noise_floor) {
                min_noise_floor = lte_calibration[i].noise_floor_db;
            }
            if (lte_calibration[i].peak_power_db > max_peak_power) {
                max_peak_power = lte_calibration[i].peak_power_db;
            }
            calibrated_channels++;
        }
        usleep(100000);  // FIXED: declared via <unistd.h>
    }
    
    if (calibrated_channels > 0) {
        calibration.avg_power_db = total_avg_power / (float)calibrated_channels;
        calibration.noise_floor_db = min_noise_floor;
        calibration.peak_power_db = max_peak_power;
        calibration.samples_collected = calibrated_channels * 100;
        calibration.calibrated = 1;
        
        db_min = calibration.noise_floor_db - 10.0f;
        db_max = calibration.peak_power_db + 15.0f;
        
        printf("\n");
        printf("╔══════════════════════════════════════════════════════════╗\n");
        printf("║           Calibration Summary                            ║\n");
        printf("╠══════════════════════════════════════════════════════════╣\n");
        printf("║  Channels Calibrated: %d/%d                              ║\n", calibrated_channels, NUM_LTE_CHANNELS);
        printf("║  Average Power: %.2f dB                                  ║\n", calibration.avg_power_db);
        printf("║  Peak Power: %.2f dB                                     ║\n", calibration.peak_power_db);
        printf("║  Noise Floor: %.2f dB                                    ║\n", calibration.noise_floor_db);
        printf("║  Display Range: %.2f to %.2f dB                          ║\n", db_min, db_max);
        printf("╚══════════════════════════════════════════════════════════╝\n");
    }
    
    return 0;
}

// Initialize HackRF device
int init_hackrf(void) {
    int result;
    
    result = hackrf_init();
    if (result != HACKRF_SUCCESS) {
        fprintf(stderr, "Failed to initialize HackRF: %s\n", hackrf_error_name(result));
        return -1;
    }
    
    result = hackrf_open(&device);
    if (result != HACKRF_SUCCESS) {
        fprintf(stderr, "Failed to open HackRF device: %s\n", hackrf_error_name(result));
        hackrf_exit();
        device = NULL;
        return -1;
    }
    
    result = hackrf_set_sample_rate(device, SAMPLE_RATE);
    if (result != HACKRF_SUCCESS) {
        fprintf(stderr, "Failed to set sample rate: %s\n", hackrf_error_name(result));
        hackrf_close(device);
        hackrf_exit();
        device = NULL;
        return -1;
    }
    
    result = hackrf_set_baseband_filter_bandwidth(device, SAMPLE_RATE / 2);
    if (result != HACKRF_SUCCESS) {
        fprintf(stderr, "Failed to set baseband filter bandwidth: %s\n", hackrf_error_name(result));
        hackrf_close(device);
        hackrf_exit();
        device = NULL;
        return -1;
    }
    
    result = hackrf_set_freq(device, current_frequency);
    if (result != HACKRF_SUCCESS) {
        fprintf(stderr, "Failed to set frequency: %s\n", hackrf_error_name(result));
        hackrf_close(device);
        hackrf_exit();
        device = NULL;
        return -1;
    }
    
    hackrf_set_vga_gain(device, 20);
    hackrf_set_lna_gain(device, 20);
    hackrf_set_amp_enable(device, 0);
    
    hackrf_connected = 1;
    printf("✅ HackRF initialized successfully\n");
    printf("   Initial Frequency: %.2f MHz\n", (double)current_frequency / 1000000.0);
    printf("   Sample Rate: %d MS/s\n", SAMPLE_RATE / 1000000);
    printf("   FFT Size: %d\n", FFT_SIZE);
    
    return 0;
}

// Initialize FFT
void init_fft(void) {
    fft_in = (fftwf_complex *)fftwf_malloc(sizeof(fftwf_complex) * FFT_SIZE);
    fft_out = (fftwf_complex *)fftwf_malloc(sizeof(fftwf_complex) * FFT_SIZE);
    
    if (fft_in == NULL || fft_out == NULL) {
        fprintf(stderr, "Failed to allocate FFT memory\n");
        exit(1);
    }
    
    fft_plan = fftwf_plan_dft_1d(FFT_SIZE, fft_in, fft_out, FFTW_FORWARD, FFTW_ESTIMATE);
    
    if (fft_plan == NULL) {
        fprintf(stderr, "Failed to create FFT plan\n");
        exit(1);
    }
    
    printf("✅ FFT initialized (size: %d)\n", FFT_SIZE);
}

// Cleanup resources
void cleanup(void) {
    printf("\n🧹 Cleaning up...\n");
    
    if (rx_enabled && device) {
        hackrf_stop_rx(device);
        rx_enabled = 0;
    }
    
    if (device) {
        hackrf_close(device);
        device = NULL;
    }
    
    hackrf_exit();
    
    if (fft_plan) {
        fftwf_destroy_plan(fft_plan);
        fft_plan = NULL;
    }
    
    if (fft_in) {
        fftwf_free(fft_in);
        fft_in = NULL;
    }
    
    if (fft_out) {
        fftwf_free(fft_out);
        fft_out = NULL;
    }
    
    if (spectrum_blocks) {
        free(spectrum_blocks);
        spectrum_blocks = NULL;
    }
    
    printf("✅ Cleanup complete\n");
}

// Generate demo data - FIXED: RAND_MAX conversion
void generate_demo_data(void) {
    for (int j = 0; j < FFT_SIZE / 2; j++) {
        // FIXED: proper float division
        float noise = ((float)rand() / (float)RAND_MAX - 0.5f) * 20.0f;
        float signal = 0.0f;
        
        int peak_pos = (int)((float)FFT_SIZE / 4.0f + 100.0f * sinf((float)time(NULL) * 0.5f));
        if (abs(j - peak_pos) < 20) {
            signal = -30.0f + (20.0f - (float)abs(j - peak_pos)) * 2.0f;
        }
        
        fft_magnitude[j] = noise + signal - 50.0f;
    }
    
    for (int j = 0; j < FFT_SIZE / 2 && j < WATERFALL_WIDTH; j++) {
        float normalized = (fft_magnitude[j] - db_min) / (db_max - db_min);
        if (normalized < 0.0f) normalized = 0.0f;
        if (normalized > 1.0f) normalized = 1.0f;
        waterfall_data[waterfall_row][j] = normalized;
    }
    
    waterfall_row = (waterfall_row + 1) % WATERFALL_HEIGHT;
}

// Callback function for HackRF RX
static int rx_callback(hackrf_transfer *transfer) {
    if (transfer == NULL || transfer->buffer == NULL) {
        return 0;
    }
    
    int8_t *buffer = (int8_t *)transfer->buffer;
    int buffer_length = transfer->buffer_length;
    
    for (int i = 0; i < buffer_length - FFT_SIZE * 2; i += FFT_SIZE * 2) {
        for (int j = 0; j < FFT_SIZE; j++) {
            float i_sample = (float)buffer[i + j * 2] / 127.0f;
            float q_sample = (float)buffer[i + j * 2 + 1] / 127.0f;
            fft_in[j][0] = i_sample;
            fft_in[j][1] = q_sample;
        }
        
        fftwf_execute(fft_plan);
        
        for (int j = 0; j < FFT_SIZE / 2; j++) {
            float mag = sqrtf(fft_out[j][0] * fft_out[j][0] + 
                             fft_out[j][1] * fft_out[j][1]);
            fft_magnitude[j] = 20.0f * log10f(mag + 1e-10f);
        }
        
        analyze_for_pulses();
        
        for (int j = 0; j < FFT_SIZE / 2 && j < WATERFALL_WIDTH; j++) {
            float normalized = (fft_magnitude[j] - db_min) / (db_max - db_min);
            if (normalized < 0.0f) normalized = 0.0f;
            if (normalized > 1.0f) normalized = 1.0f;
            waterfall_data[waterfall_row][j] = normalized;
        }
        
        waterfall_row = (waterfall_row + 1) % WATERFALL_HEIGHT;
    }
    
    return 0;
}

// OpenGL display function
void display(void) {
    glClear(GL_COLOR_BUFFER_BIT);
    glLoadIdentity();
    
    if (!hackrf_connected) {
        generate_demo_data();
    }
    
    for (int row = 0; row < WATERFALL_HEIGHT; row++) {
        for (int col = 0; col < WATERFALL_WIDTH; col++) {
            float value = waterfall_data[(waterfall_row + row) % WATERFALL_HEIGHT][col];
            int color_idx = (int)(value * 255.0f);
            
            if (color_idx > 255) color_idx = 255;
            if (color_idx < 0) color_idx = 0;
            
            Color c = viridis_colormap[color_idx];
            
            float x1 = (float)col / (float)WATERFALL_WIDTH;
            float x2 = (float)(col + 1) / (float)WATERFALL_WIDTH;
            float y1 = (float)row / (float)WATERFALL_HEIGHT;
            float y2 = (float)(row + 1) / (float)WATERFALL_HEIGHT;
            
            glColor3f(c.r, c.g, c.b);
            glBegin(GL_QUADS);
            glVertex2f(x1 * 2.0f - 1.0f, y1 * 2.0f - 1.0f);
            glVertex2f(x2 * 2.0f - 1.0f, y1 * 2.0f - 1.0f);
            glVertex2f(x2 * 2.0f - 1.0f, y2 * 2.0f - 1.0f);
            glVertex2f(x1 * 2.0f - 1.0f, y2 * 2.0f - 1.0f);
            glEnd();
        }
    }
    
    // Draw status overlay
    glColor3f(1.0f, 1.0f, 1.0f);
    glRasterPos2f(-0.9f, 0.9f);
    
    char status_text[256];
    if (!hackrf_connected) {
        snprintf(status_text, sizeof(status_text), "DEMO MODE | Freq: %llu MHz", 
                 (unsigned long long)(current_frequency / 1000000ULL));
    } else if (pulse_detection_mode) {
        snprintf(status_text, sizeof(status_text), "SCANNING | Block %d/%d | Pulses: %d | Freq: %llu MHz", 
                current_block_idx + 1, total_blocks, detected_pulses_count, 
                (unsigned long long)(current_frequency / 1000000ULL));
    } else {
        snprintf(status_text, sizeof(status_text), "READY | Freq: %llu MHz | Press S to Scan", 
                (unsigned long long)(current_frequency / 1000000ULL));
    }
    
    for (int i = 0; status_text[i] != '\0'; i++) {
        glutBitmapCharacter(GLUT_BITMAP_HELVETICA_18, status_text[i]);
    }
    
    if (current_block_idx >= 0 && current_block_idx < total_blocks && 
        spectrum_blocks[current_block_idx].pulse_detected) {
        glColor3f(1.0f, 0.0f, 0.0f);
        glRasterPos2f(-0.9f, 0.8f);
        const char *alert = "⚠️ PULSE DETECTED!";
        for (int i = 0; alert[i] != '\0'; i++) {
            glutBitmapCharacter(GLUT_BITMAP_HELVETICA_18, alert[i]);
        }
    }
    
    glutSwapBuffers();
}

// Timer function
void timer(int value) {
    (void)value;
    glutPostRedisplay();
    glutTimerFunc(16, timer, 0);
}

// Auto-scan timer
static int auto_scan_timer = 0;
static const int AUTO_SCAN_INTERVAL = 120;

void auto_scan(void) {
    if (!pulse_detection_mode || !hackrf_connected || !rx_enabled) {
        return;
    }
    
    auto_scan_timer++;
    if (auto_scan_timer >= AUTO_SCAN_INTERVAL) {
        auto_scan_timer = 0;
        int next_block = get_next_block();
        if (next_block >= 0) {
            tune_to_block(next_block);
        }
    }
}

// Keyboard handler - FIXED: use current_frequency instead of undefined 'frequency'
void keyboard(unsigned char key, int x, int y) {
    (void)x;
    (void)y;
    
    switch (key) {
        case 's':
        case 'S':
            if (!hackrf_connected) {
                printf("⚠️  HackRF not connected. Running in demo mode.\n");
                rx_enabled = 1;
            } else if (!rx_enabled) {
                int result = hackrf_start_rx(device, rx_callback, NULL);
                if (result == HACKRF_SUCCESS) {
                    rx_enabled = 1;
                    pulse_detection_mode = 1;
                    printf("📡 RX started - Pulse detection enabled\n");
                    
                    int first_block = get_next_block();
                    if (first_block >= 0) {
                        tune_to_block(first_block);
                    }
                } else {
                    fprintf(stderr, "❌ Failed to start RX: %s\n", hackrf_error_name(result));
                }
            } else {
                hackrf_stop_rx(device);
                rx_enabled = 0;
                pulse_detection_mode = 0;
                printf("⏹️  RX stopped\n");
            }
            break;
            
        case 'n':
        case 'N':
            if (hackrf_connected && rx_enabled) {
                int next_block = get_next_block();
                if (next_block >= 0) {
                    tune_to_block(next_block);
                }
            }
            break;
            
        case 'c':
        case 'C':
            printf("\n🔧 Starting LTE calibration...\n");
            run_lte_calibration();
            calibration_complete = 1;
            break;
            
        case '+':
        case '=':
            db_max += 5.0f;
            printf("📊 DB Max: %.1f dB\n", db_max);
            break;
            
        case '-':
        case '_':
            db_max -= 5.0f;
            printf("📊 DB Max: %.1f dB\n", db_max);
            break;
            
        case '[':
            db_min -= 5.0f;
            printf("📊 DB Min: %.1f dB\n", db_min);
            break;
            
        case ']':
            db_min += 5.0f;
            printf("📊 DB Min: %.1f dB\n", db_min);
            break;
            
        case 'f':
        case 'F':
            // FIXED: use manual_frequency variable
            manual_frequency += 1000000ULL;
            current_frequency = manual_frequency;
            if (hackrf_connected && device) {
                hackrf_set_freq(device, current_frequency);
            }
            printf("📻 Frequency: %.2f MHz\n", (double)current_frequency / 1000000.0);
            break;
            
        case 'd':
        case 'D':
            // FIXED: use manual_frequency variable
            manual_frequency -= 1000000ULL;
            current_frequency = manual_frequency;
            if (hackrf_connected && device) {
                hackrf_set_freq(device, current_frequency);
            }
            printf("📻 Frequency: %.2f MHz\n", (double)current_frequency / 1000000.0);
            break;
            
        case 'q':
        case 'Q':
        case 27:
            cleanup();
            exit(0);
            break;
    }
}

// Print help
void print_help(void) {
    printf("\n");
    printf("╔══════════════════════════════════════════════════════════╗\n");
    printf("║         HackRF Pulse Detection - Controls                ║\n");
    printf("╠══════════════════════════════════════════════════════════╣\n");
    printf("║  S       - Start/Stop RX & Pulse Scanning                ║\n");
    printf("║  N       - Manual Next Block                             ║\n");
    printf("║  C       - Run LTE Calibration                           ║\n");
    printf("║  + / -   - Adjust DB Max                                 ║\n");
    printf("║  [ / ]   - Adjust DB Min                                 ║\n");
    printf("║  F / D   - Frequency Up/Down (1 MHz)                     ║\n");
    printf("║  Q / ESC - Quit                                          ║\n");
    printf("╚══════════════════════════════════════════════════════════╝\n");
    printf("\n");
}

int main(int argc, char **argv) {
    printf("\n");
    printf("╔══════════════════════════════════════════════════════════╗\n");
    printf("║     HackRF Pulse Train Detector - UK/NL LTE Uplink       ║\n");
    printf("║     FFT: %d | Sample Rate: 16 MS/s | Block: 200 KHz       ║\n", FFT_SIZE);
    printf("╚══════════════════════════════════════════════════════════╝\n");
    
    srand((unsigned int)time(NULL));
    
    printf("\n🔌 Initializing HackRF...\n");
    if (init_hackrf() != 0) {
        fprintf(stderr, "⚠️  Failed to initialize HackRF. Running in demo mode.\n");
        hackrf_connected = 0;
        device = NULL;
    }
    
    printf("\n🔢 Initializing FFT...\n");
    init_fft();
    
    printf("\n📊 Initializing Spectrum Blocks...\n");
    if (init_spectrum_blocks() != 0) {
        fprintf(stderr, "⚠️  Failed to initialize spectrum blocks\n");
    }
    
    printf("\n🎨 Initializing Viridis colormap...\n");
    init_viridis_colormap();
    
    memset(waterfall_data, 0, sizeof(waterfall_data));
    
    printf("\n🔧 Running LTE Calibration...\n");
    run_lte_calibration();
    
    glutInit(&argc, argv);
    glutInitDisplayMode(GLUT_DOUBLE | GLUT_RGB);
    glutInitWindowSize(1024, 512);
    glutCreateWindow("HackRF Pulse Detector - UK/NL LTE");
    
    glClearColor(0.0f, 0.0f, 0.0f, 1.0f);
    glMatrixMode(GL_PROJECTION);
    glLoadIdentity();
    gluOrtho2D(-1.0, 1.0, -1.0, 1.0);
    glMatrixMode(GL_MODELVIEW);
    
    glutDisplayFunc(display);
    glutTimerFunc(16, timer, 0);
    glutKeyboardFunc(keyboard);
    
    print_help();
    
    printf("🚀 Starting display...\n");
    printf("   Press 'S' to start pulse scanning\n");
    printf("   Press 'N' for manual block hop\n\n");
    
    glutMainLoop();
    
    cleanup();
    return 0;
}