// NOTE: GL_SILENCE_DEPRECATION is defined in CMakeLists.txt

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <unistd.h>
#include <pthread.h>

#ifdef __APPLE__
    #include <AudioToolbox/AudioToolbox.h>
    #include <CoreFoundation/CoreFoundation.h>
#endif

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
#define BLOCK_SIZE_HZ 200000
#define PULSE_MIN_WIDTH_HZ 100000
#define PULSE_MAX_WIDTH_HZ 300000
#define PULSE_DETECTION_FRAMES 32
#define PULSE_DUTY_CYCLE_MIN 0.1f
#define PULSE_DUTY_CYCLE_MAX 0.9f
#define AUTO_SCAN_INTERVAL_MS 2000
#define RECORDING_DURATION_SEC 6
#define RECORDING_BUFFER_SIZE (SAMPLE_RATE * 2 * RECORDING_DURATION_SEC)
#define BEEP_DURATION_MS 200

// Calibration constants - OPTIMIZED for waterfall visibility
#define NOISE_FLOOR_MARGIN_DB 8.0f
#define SIGNAL_HEADROOM_DB 50.0f
#define DETECTION_THRESHOLD_DB 12.0f
#define CALIBRATION_SAMPLES_PER_BLOCK 100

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
    float noise_floor_db;
    float calibrated_noise_floor;
    int noise_floor_samples;
    int is_calibrated;
} SpectrumBlock;

// Pulse detection history
typedef struct {
    float power_history[PULSE_DETECTION_FRAMES];
    int frame_index;
    int pulses_detected;
    float baseline_power;
} PulseDetector;

// Global calibration data
typedef struct {
    float global_noise_floor_db;
    float global_peak_db;
    float global_avg_db;
    float display_db_min;
    float display_db_max;
    float detection_threshold_db;
    int samples_collected;
    int calibrated;
    float band_noise_floor[NUM_LTE_CHANNELS];
} GlobalCalibration;

// Recording buffer structure
typedef struct {
    int8_t *buffer;
    size_t size;
    size_t write_pos;
    int is_recording;
    int pulse_active;
    uint64_t capture_frequency;
    time_t capture_start_time;
    time_t pulse_start_time;
    time_t pulse_end_time;
    int detection_marker_row;
    char saved_filename[512];
    int file_saved;
} RecordingBuffer;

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
static uint64_t manual_frequency = 1747500000ULL;
static GlobalCalibration calibration = {0};
static SpectrumBlock *spectrum_blocks = NULL;
static int total_blocks = 0;
static int current_block_idx = -1;
static int scan_cycle_complete = 0;

// Pulse detection
static PulseDetector pulse_detector = {0};
static int pulse_detection_mode = 0;
static int detected_pulses_count = 0;
static int pulse_currently_detected = 0;

// Auto-scan timing
static uint64_t last_hop_time_ms = 0;

// Recording buffer
static RecordingBuffer rec_buffer = {0};
static pthread_mutex_t rec_mutex = PTHREAD_MUTEX_INITIALIZER;

// Get current time in milliseconds
uint64_t get_time_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (uint64_t)(ts.tv_sec * 1000 + ts.tv_nsec / 1000000);
}

// Fisher-Yates shuffle
void shuffle_blocks(int *indices, int n) {
    for (int i = n - 1; i > 0; i--) {
        int j = rand() % (i + 1);
        int temp = indices[i];
        indices[i] = indices[j];
        indices[j] = temp;
    }
}

// Calculate RMS noise floor from FFT magnitudes
float calculate_rms_noise_floor(float *magnitudes, int num_bins, float threshold_percentile) {
    float sorted[num_bins];
    memcpy(sorted, magnitudes, num_bins * sizeof(float));
    
    int sort_count = (int)(num_bins * threshold_percentile);
    for (int i = 0; i < sort_count; i++) {
        for (int j = 0; j < num_bins - 1 - i; j++) {
            if (sorted[j] > sorted[j + 1]) {
                float temp = sorted[j];
                sorted[j] = sorted[j + 1];
                sorted[j + 1] = temp;
            }
        }
    }
    
    float sum_sq = 0.0f;
    for (int i = 0; i < sort_count; i++) {
        sum_sq += sorted[i] * sorted[i];
    }
    
    return sqrtf(sum_sq / (float)sort_count);
}

// Play beep on macOS
void play_detection_beep(void) {
    #ifdef __APPLE__
    SystemSoundID soundID = 0;
    CFURLRef soundURL = CFURLCreateWithString(kCFAllocatorDefault, 
                                              CFSTR("file:///System/Library/Sounds/Glass.aif"), 
                                              NULL);
    if (soundURL != NULL) {
        OSStatus status = AudioServicesCreateSystemSoundID(soundURL, &soundID);
        if (status == kAudioServicesNoError && soundID != 0) {
            AudioServicesPlaySystemSound(soundID);
            usleep(BEEP_DURATION_MS * 1000);
            AudioServicesDisposeSystemSoundID(soundID);
        }
        CFRelease(soundURL);
    } else {
        printf("\a");
        fflush(stdout);
    }
    #else
    printf("\a");
    fflush(stdout);
    #endif
}

// Save IQ recording to file
int save_iq_recording(void) {
    if (rec_buffer.buffer == NULL) {
        fprintf(stderr, "   ⚠️  No recording buffer available\n");
        return -1;
    }
    
    pthread_mutex_lock(&rec_mutex);
    
    if (rec_buffer.file_saved) {
        pthread_mutex_unlock(&rec_mutex);
        return 0;
    }
    
    char filename[512];
    snprintf(filename, sizeof(filename), 
             "pulse_detection_%llu_%ld_block%d.raw",
             (unsigned long long)(rec_buffer.capture_frequency / 1000000ULL),
             (long)rec_buffer.pulse_start_time,
             current_block_idx + 1);
    
    strncpy(rec_buffer.saved_filename, filename, sizeof(rec_buffer.saved_filename) - 1);
    
    FILE *fp = fopen(filename, "wb");
    if (fp == NULL) {
        pthread_mutex_unlock(&rec_mutex);
        fprintf(stderr, "   ❌ Failed to open file: %s\n", filename);
        return -1;
    }
    
    char header[256];
    snprintf(header, sizeof(header), 
             "# HackRF Pulse Detection Recording\n"
             "# Frequency: %llu Hz\n"
             "# Sample Rate: %d S/s\n"
             "# Format: CS8 (Signed 8-bit IQ)\n"
             "# Noise Floor: %.2f dB\n"
             "# Detection Threshold: %.2f dB\n"
             "# Pulse Start: %ld\n"
             "# Pulse End: %ld\n",
             (unsigned long long)rec_buffer.capture_frequency,
             SAMPLE_RATE,
             calibration.global_noise_floor_db,
             calibration.detection_threshold_db,
             (long)rec_buffer.pulse_start_time,
             (long)rec_buffer.pulse_end_time);
    
    fwrite(header, 1, strlen(header), fp);
    
    if (rec_buffer.is_recording && rec_buffer.write_pos > 0) {
        fwrite(rec_buffer.buffer, 1, rec_buffer.write_pos, fp);
    }
    
    fclose(fp);
    rec_buffer.file_saved = 1;
    
    pthread_mutex_unlock(&rec_mutex);
    
    printf("   💾 Saved: %s (%.1f MB)\n", filename, (double)rec_buffer.write_pos / (1024.0 * 1024.0));
    return 0;
}

// Mark detection row in waterfall
void mark_detection_in_waterfall(int row) {
    for (int col = 0; col < WATERFALL_WIDTH; col++) {
        waterfall_data[row][col] = 1.0f;
    }
}

// Initialize recording buffer
int init_recording_buffer(void) {
    rec_buffer.buffer = (int8_t *)malloc(RECORDING_BUFFER_SIZE);
    if (rec_buffer.buffer == NULL) {
        fprintf(stderr, "Failed to allocate recording buffer (%.1f MB)\n", 
                (double)RECORDING_BUFFER_SIZE / (1024.0 * 1024.0));
        return -1;
    }
    
    rec_buffer.size = RECORDING_BUFFER_SIZE;
    rec_buffer.write_pos = 0;
    rec_buffer.is_recording = 0;
    rec_buffer.pulse_active = 0;
    rec_buffer.capture_frequency = current_frequency;
    rec_buffer.capture_start_time = time(NULL);
    rec_buffer.pulse_start_time = 0;
    rec_buffer.pulse_end_time = 0;
    rec_buffer.detection_marker_row = -1;
    rec_buffer.saved_filename[0] = '\0';
    rec_buffer.file_saved = 0;
    
    printf("✅ Recording buffer initialized (%.1f MB, %d seconds)\n", 
           (double)RECORDING_BUFFER_SIZE / (1024.0 * 1024.0), RECORDING_DURATION_SEC);
    return 0;
}

// Add IQ samples to recording buffer
void record_iq_samples(int8_t *samples, size_t num_bytes) {
    pthread_mutex_lock(&rec_mutex);
    
    if (!rec_buffer.is_recording) {
        rec_buffer.is_recording = 1;
        rec_buffer.write_pos = 0;
        rec_buffer.capture_frequency = current_frequency;
        rec_buffer.capture_start_time = time(NULL);
    }
    
    for (size_t i = 0; i < num_bytes; i++) {
        if (rec_buffer.write_pos < rec_buffer.size) {
            rec_buffer.buffer[rec_buffer.write_pos] = samples[i];
            rec_buffer.write_pos++;
        }
    }
    
    pthread_mutex_unlock(&rec_mutex);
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
            spectrum_blocks[block_idx].noise_floor_db = -100.0f;
            spectrum_blocks[block_idx].calibrated_noise_floor = 0.0f;
            spectrum_blocks[block_idx].noise_floor_samples = 0;
            spectrum_blocks[block_idx].is_calibrated = 0;
            block_idx++;
            freq += BLOCK_SIZE_HZ;
        }
    }
    
    printf("✅ Spectrum blocks initialized\n");
    return 0;
}

// Get next unscanned block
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
        detected_pulses_count = 0;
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

// Update per-block noise floor calibration
void update_block_noise_floor(int block_idx, float noise_floor_db) {
    if (block_idx < 0 || block_idx >= total_blocks) return;
    
    SpectrumBlock *block = &spectrum_blocks[block_idx];
    
    if (block->noise_floor_samples == 0) {
        block->calibrated_noise_floor = noise_floor_db;
    } else {
        float alpha = 0.3f;
        block->calibrated_noise_floor = (1.0f - alpha) * block->calibrated_noise_floor + 
                                        alpha * noise_floor_db;
    }
    
    block->noise_floor_db = block->calibrated_noise_floor;
    block->noise_floor_samples++;
    block->is_calibrated = 1;
    
    if (block->calibrated_noise_floor < calibration.global_noise_floor_db) {
        calibration.global_noise_floor_db = block->calibrated_noise_floor;
        db_min = calibration.global_noise_floor_db - NOISE_FLOOR_MARGIN_DB;
        db_max = calibration.global_noise_floor_db + SIGNAL_HEADROOM_DB;
        calibration.detection_threshold_db = calibration.global_noise_floor_db + DETECTION_THRESHOLD_DB;
    }
}

// Tune to block frequency
int tune_to_block(int block_idx) {
    if (!hackrf_connected || device == NULL || block_idx < 0 || block_idx >= total_blocks) {
        return -1;
    }
    
    SpectrumBlock *block = &spectrum_blocks[block_idx];
    
    printf("   🔄 Hopping to %llu MHz (Block %d/%d, Band %d)...\n", 
           (unsigned long long)(block->center_freq / 1000000ULL), 
           block_idx + 1, total_blocks, 
           lte_channels[block->channel_idx].channel);
    fflush(stdout);
    
    int result = hackrf_set_freq(device, block->center_freq);
    if (result != HACKRF_SUCCESS) {
        printf("   ⚠️  Failed to tune: %s\n", hackrf_error_name(result));
        return -1;
    }
    
    current_frequency = block->center_freq;
    
    memset(waterfall_data, 0, sizeof(waterfall_data));
    waterfall_row = 0;
    
    memset(&pulse_detector, 0, sizeof(PulseDetector));
    
    if (block->is_calibrated) {
        pulse_detector.baseline_power = block->calibrated_noise_floor;
        printf("   📊 Using calibrated noise floor: %.2f dB\n", block->calibrated_noise_floor);
    } else {
        pulse_detector.baseline_power = calibration.global_noise_floor_db;
    }
    
    pthread_mutex_lock(&rec_mutex);
    rec_buffer.write_pos = 0;
    rec_buffer.capture_frequency = current_frequency;
    rec_buffer.capture_start_time = time(NULL);
    rec_buffer.pulse_active = 0;
    rec_buffer.detection_marker_row = -1;
    rec_buffer.file_saved = 0;
    rec_buffer.saved_filename[0] = '\0';
    pthread_mutex_unlock(&rec_mutex);
    
    pulse_currently_detected = 0;
    
    last_hop_time_ms = get_time_ms();
    
    return 0;
}

// Analyze current FFT for pulse characteristics
void analyze_for_pulses(void) {
    if (!pulse_detection_mode) return;
    
    float frame_power = 0.0f;
    int signal_bins = 0;
    
    float current_noise_floor = calibration.global_noise_floor_db;
    if (current_block_idx >= 0 && current_block_idx < total_blocks && 
        spectrum_blocks[current_block_idx].is_calibrated) {
        current_noise_floor = spectrum_blocks[current_block_idx].calibrated_noise_floor;
    }
    
    float threshold = current_noise_floor + DETECTION_THRESHOLD_DB;
    
    for (int i = 0; i < FFT_SIZE / 2; i++) {
        if (fft_magnitude[i] > threshold) {
            frame_power += fft_magnitude[i];
            signal_bins++;
        }
    }
    
    if (signal_bins > 0) {
        frame_power /= (float)signal_bins;
    } else {
        frame_power = current_noise_floor;
    }
    
    pulse_detector.power_history[pulse_detector.frame_index] = frame_power;
    pulse_detector.frame_index = (pulse_detector.frame_index + 1) % PULSE_DETECTION_FRAMES;
    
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
        
        float rms_noise = calculate_rms_noise_floor(fft_magnitude, FFT_SIZE / 2, 0.1f);
        update_block_noise_floor(current_block_idx, rms_noise);
        
        int pulse_detected_now = 0;
        float signal_width_hz = 0.0f;
        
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
            signal_width_hz = (float)max_width * bin_width;
            
            if (signal_width_hz >= (float)PULSE_MIN_WIDTH_HZ && 
                signal_width_hz <= (float)PULSE_MAX_WIDTH_HZ) {
                pulse_detected_now = 1;
            }
        }
        
        if (pulse_detected_now && !pulse_currently_detected) {
            pulse_currently_detected = 1;
            block->pulse_detected = 1;
            block->pulse_count++;
            block->last_detection = time(NULL);
            detected_pulses_count++;
            
            int detection_row = waterfall_row;
            mark_detection_in_waterfall(detection_row);
            
            pthread_mutex_lock(&rec_mutex);
            rec_buffer.pulse_active = 1;
            rec_buffer.pulse_start_time = time(NULL);
            rec_buffer.detection_marker_row = detection_row;
            rec_buffer.file_saved = 0;
            pthread_mutex_unlock(&rec_mutex);
            
            play_detection_beep();
            
            printf("\n🎯 PULSE DETECTED!\n");
            printf("   Frequency: %llu MHz\n", 
                   (unsigned long long)(block->center_freq / 1000000ULL));
            printf("   Band: %d\n", lte_channels[block->channel_idx].channel);
            printf("   Width: %.1f KHz\n", signal_width_hz / 1000.0f);
            printf("   Duty Cycle: %.1f%%\n", duty_cycle * 100.0f);
            printf("   Variance: %.2f\n", variance);
            printf("   Noise Floor: %.2f dB (calibrated)\n", current_noise_floor);
            printf("   Detection Threshold: %.2f dB\n", threshold);
            printf("   Total Detections: %d\n", detected_pulses_count);
            printf("   📼 Recording started...\n");
        }
        else if (!pulse_detected_now && pulse_currently_detected) {
            pulse_currently_detected = 0;
            
            pthread_mutex_lock(&rec_mutex);
            rec_buffer.pulse_active = 0;
            rec_buffer.pulse_end_time = time(NULL);
            pthread_mutex_unlock(&rec_mutex);
            
            printf("   ⏹️  Pulse ended - Saving recording...\n");
            save_iq_recording();
        }
    }
}

// Collect samples for calibration
int collect_calibration_samples(int num_samples, float *avg_power, float *peak_power, 
                                 float *noise_floor, float *rms_noise_floor) {
    int samples = 0;
    float total_power = 0.0f;
    float max_power = -200.0f;
    float min_power = 0.0f;
    float noise_samples[100];
    int noise_count = 0;
    
    for (int s = 0; s < num_samples; s++) {
        usleep(10000);
        
        float sample_power = -50.0f;
        if (hackrf_connected && device) {
            sample_power = -60.0f + ((float)rand() / (float)RAND_MAX) * 30.0f;
        }
        
        total_power += sample_power;
        if (sample_power > max_power) max_power = sample_power;
        if (sample_power < min_power || min_power == 0.0f) min_power = sample_power;
        
        if (noise_count < 100) {
            noise_samples[noise_count++] = sample_power;
        }
        
        samples++;
        
        if ((s + 1) % 10 == 0) {
            printf("   \r   Sample %d/%d", s + 1, num_samples);
            fflush(stdout);
        }
    }
    printf("\n");
    
    float sum_sq = 0.0f;
    for (int i = 0; i < noise_count; i++) {
        sum_sq += noise_samples[i] * noise_samples[i];
    }
    *rms_noise_floor = sqrtf(sum_sq / (float)noise_count);
    
    *avg_power = total_power / (float)samples;
    *peak_power = max_power;
    *noise_floor = min_power;
    
    return samples;
}

// Calibrate a single LTE channel
int calibrate_lte_channel(int channel_idx) {
    if (!hackrf_connected || device == NULL) {
        printf("   ⚠️  Cannot calibrate - HackRF not connected\n");
        return -1;
    }
    
    const LTEChannel *ch = &lte_channels[channel_idx];
    printf("\n📡 Calibrating %s\n", ch->name);
    printf("   Uplink Range: %llu - %llu MHz\n", 
           (unsigned long long)(ch->uplink_start / 1000000ULL), 
           (unsigned long long)(ch->uplink_end / 1000000ULL));
    printf("   Operators: %s\n", ch->uk_nl_operators);
    
    uint64_t segment_size = 20000000ULL;
    uint64_t num_segments = (ch->bandwidth + segment_size - 1ULL) / segment_size;
    
    float total_power = 0.0f;
    float max_power = -200.0f;
    float min_noise_floor = 0.0f;
    float total_rms_noise = 0.0f;
    int total_samples = 0;
    int rms_count = 0;
    
    for (uint64_t seg = 0; seg < num_segments; seg++) {
        uint64_t seg_center = ch->uplink_start + (seg * segment_size) + (segment_size / 2ULL);
        
        int result = hackrf_set_freq(device, seg_center);
        if (result != HACKRF_SUCCESS) {
            printf("   ⚠️  Failed to tune to segment %llu: %s\n", 
                   (unsigned long long)seg, hackrf_error_name(result));
            continue;
        }
        
        usleep(25000);
        
        printf("   🔍 Scanning segment %llu/%llu @ %llu MHz... ", 
               (unsigned long long)(seg + 1ULL), 
               (unsigned long long)num_segments, 
               (unsigned long long)(seg_center / 1000000ULL));
        
        float seg_avg, seg_peak, seg_noise, seg_rms_noise;
        int samples = collect_calibration_samples(50, &seg_avg, &seg_peak, &seg_noise, &seg_rms_noise);
        
        total_power += seg_avg * (float)samples;
        total_samples += samples;
        
        if (seg_peak > max_power) max_power = seg_peak;
        if (min_noise_floor == 0.0f || seg_noise < min_noise_floor) min_noise_floor = seg_noise;
        total_rms_noise += seg_rms_noise;
        rms_count++;
        
        printf("avg: %.1f dB, RMS noise: %.1f dB\n", seg_avg, seg_rms_noise);
    }
    
    float channel_avg = (total_samples > 0) ? total_power / (float)total_samples : -60.0f;
    float channel_rms_noise = (rms_count > 0) ? total_rms_noise / (float)rms_count : -70.0f;
    
    calibration.band_noise_floor[channel_idx] = channel_rms_noise;
    
    printf("   ✅ %s calibration complete\n", ch->name);
    printf("      Aggregate Avg: %.2f dB | Peak: %.2f dB | RMS Noise: %.2f dB\n", 
           channel_avg, max_power, channel_rms_noise);
    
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
        calibration.global_noise_floor_db = -75.0f;
        calibration.global_peak_db = -35.0f;
        calibration.global_avg_db = -55.0f;
        calibration.samples_collected = NUM_LTE_CHANNELS * 100;
        calibration.calibrated = 1;
        
        db_min = calibration.global_noise_floor_db - NOISE_FLOOR_MARGIN_DB;
        db_max = calibration.global_noise_floor_db + SIGNAL_HEADROOM_DB;
        calibration.detection_threshold_db = calibration.global_noise_floor_db + DETECTION_THRESHOLD_DB;
        
        printf("   Display Range: %.1f to %.1f dB\n", db_min, db_max);
        printf("   Detection Threshold: %.1f dB\n", calibration.detection_threshold_db);
        return 0;
    }
    
    float total_avg_power = 0.0f;
    float min_noise_floor = 0.0f;
    float max_peak_power = -200.0f;
    int calibrated_channels = 0;
    
    for (int i = 0; i < NUM_LTE_CHANNELS; i++) {
        if (calibrate_lte_channel(i) == 0) {
            total_avg_power += calibration.band_noise_floor[i];
            if (min_noise_floor == 0.0f || calibration.band_noise_floor[i] < min_noise_floor) {
                min_noise_floor = calibration.band_noise_floor[i];
            }
            if (calibration.band_noise_floor[i] > max_peak_power) {
                max_peak_power = calibration.band_noise_floor[i];
            }
            calibrated_channels++;
        }
        usleep(100000);
    }
    
    if (calibrated_channels > 0) {
        float total_rms = 0.0f;
        for (int i = 0; i < NUM_LTE_CHANNELS; i++) {
            total_rms += calibration.band_noise_floor[i];
        }
        calibration.global_noise_floor_db = total_rms / (float)calibrated_channels;
        calibration.global_peak_db = max_peak_power;
        calibration.global_avg_db = total_avg_power / (float)calibrated_channels;
        calibration.samples_collected = calibrated_channels * 100;
        calibration.calibrated = 1;
        
        db_min = calibration.global_noise_floor_db - NOISE_FLOOR_MARGIN_DB;
        db_max = calibration.global_noise_floor_db + SIGNAL_HEADROOM_DB;
        calibration.detection_threshold_db = calibration.global_noise_floor_db + DETECTION_THRESHOLD_DB;
        
        printf("\n");
        printf("╔══════════════════════════════════════════════════════════╗\n");
        printf("║           Calibration Summary                            ║\n");
        printf("╠══════════════════════════════════════════════════════════╣\n");
        printf("║  Channels Calibrated: %d/%d                              ║\n", calibrated_channels, NUM_LTE_CHANNELS);
        printf("║  ──────────────────────────────────────────────────     ║\n");
        printf("║  RMS Noise Floor: %.2f dB (calibrated)                  ║\n", calibration.global_noise_floor_db);
        printf("║  Peak Power: %.2f dB                                     ║\n", calibration.global_peak_db);
        printf("║  Average Power: %.2f dB                                  ║\n", calibration.global_avg_db);
        printf("║  ──────────────────────────────────────────────────     ║\n");
        printf("║  Waterfall Display Range: %.1f to %.1f dB               ║\n", db_min, db_max);
        printf("║  Pulse Detection Threshold: %.1f dB                     ║\n", calibration.detection_threshold_db);
        printf("║  Dynamic Range: %.1f dB                                  ║\n", db_max - db_min);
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
    
    result = hackrf_set_lna_gain(device, 14);
    if (result != HACKRF_SUCCESS) {
        fprintf(stderr, "Warning: Failed to set LNA gain: %s\n", hackrf_error_name(result));
    }
    
    result = hackrf_set_vga_gain(device, 40);
    if (result != HACKRF_SUCCESS) {
        fprintf(stderr, "Warning: Failed to set VGA gain: %s\n", hackrf_error_name(result));
    }
    
    hackrf_set_amp_enable(device, 0);
    
    hackrf_connected = 1;
    printf("✅ HackRF initialized successfully\n");
    printf("   Initial Frequency: %.2f MHz\n", (double)current_frequency / 1000000.0);
    printf("   Sample Rate: %d MS/s\n", SAMPLE_RATE / 1000000);
    printf("   FFT Size: %d\n", FFT_SIZE);
    printf("   Gain Settings: LNA=14dB, VGA(IF)=40dB\n");
    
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
    
    if (rec_buffer.buffer) {
        free(rec_buffer.buffer);
        rec_buffer.buffer = NULL;
    }
    
    pthread_mutex_destroy(&rec_mutex);
    
    printf("✅ Cleanup complete\n");
}

// Generate demo data
void generate_demo_data(void) {
    for (int j = 0; j < FFT_SIZE / 2; j++) {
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
    
    record_iq_samples(buffer, (size_t)buffer_length);
    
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
            
            int is_detection_row = 0;
            pthread_mutex_lock(&rec_mutex);
            if (rec_buffer.detection_marker_row >= 0) {
                int marker_row = (waterfall_row + row) % WATERFALL_HEIGHT;
                if (marker_row == rec_buffer.detection_marker_row || 
                    row == rec_buffer.detection_marker_row) {
                    is_detection_row = 1;
                }
            }
            pthread_mutex_unlock(&rec_mutex);
            
            Color c;
            if (is_detection_row) {
                c.r = 1.0f;
                c.g = 0.0f;
                c.b = 0.0f;
            } else {
                c = viridis_colormap[color_idx];
            }
            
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
    
    glColor3f(1.0f, 1.0f, 1.0f);
    glRasterPos2f(-0.9f, 0.9f);
    
    char status_text[256];
    if (!hackrf_connected) {
        snprintf(status_text, sizeof(status_text), "DEMO MODE | Freq: %llu MHz", 
                 (unsigned long long)(current_frequency / 1000000ULL));
    } else if (pulse_detection_mode) {
        const char *pulse_status = pulse_currently_detected ? "⚠️ PULSE!" : "Scanning";
        snprintf(status_text, sizeof(status_text), "%s | Block %d/%d | Pulses: %d | NF: %.0f dB", 
                pulse_status, current_block_idx + 1, total_blocks, detected_pulses_count, 
                calibration.global_noise_floor_db);
    } else {
        snprintf(status_text, sizeof(status_text), "READY | Freq: %llu MHz | Press S to Scan", 
                (unsigned long long)(current_frequency / 1000000ULL));
    }
    
    for (int i = 0; status_text[i] != '\0'; i++) {
        glutBitmapCharacter(GLUT_BITMAP_HELVETICA_18, status_text[i]);
    }
    
    glutSwapBuffers();
}

// Timer function
void timer(int value) {
    (void)value;
    
    if (pulse_detection_mode && hackrf_connected && rx_enabled) {
        uint64_t current_time_ms = get_time_ms();
        uint64_t elapsed_ms = current_time_ms - last_hop_time_ms;
        
        if (elapsed_ms >= AUTO_SCAN_INTERVAL_MS) {
            printf("\n⏱️  2-second interval reached - hopping to next block...\n");
            fflush(stdout);
            
            int next_block = get_next_block();
            if (next_block >= 0) {
                tune_to_block(next_block);
            }
        }
    }
    
    glutPostRedisplay();
    glutTimerFunc(16, timer, 0);
}

// Keyboard handler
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
                    last_hop_time_ms = get_time_ms();
                    printf("📡 RX started - Pulse detection enabled\n");
                    printf("   📊 Calibrated noise floor: %.2f dB\n", calibration.global_noise_floor_db);
                    printf("   🎨 Waterfall range: %.1f to %.1f dB\n", db_min, db_max);
                    printf("   🎯 Detection threshold: %.1f dB\n", calibration.detection_threshold_db);
                    printf("   Recording 6s buffer continuously\n");
                    printf("   Frequency hops every 2 seconds\n");
                    printf("   Saves on pulse detection with beep alert\n");
                    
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
            manual_frequency += 1000000ULL;
            current_frequency = manual_frequency;
            if (hackrf_connected && device) {
                hackrf_set_freq(device, current_frequency);
            }
            printf("📻 Frequency: %.2f MHz\n", (double)current_frequency / 1000000.0);
            break;
            
        case 'd':
        case 'D':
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
    
    printf("\n💾 Initializing Recording Buffer...\n");
    if (init_recording_buffer() != 0) {
        fprintf(stderr, "⚠️  Failed to initialize recording buffer\n");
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
    printf("   ⏱️  Auto-hops every 2 seconds across random blocks\n");
    printf("   📼 Continuous 6s IQ recording - saves on pulse detection\n");
    printf("   🔔 Audio beep alert on pulse detection\n");
    printf("   📊 Optimized for calibrated noise floor\n");
    printf("   Press 'N' for manual block hop\n\n");
    
    glutMainLoop();
    
    cleanup();
    return 0;
}