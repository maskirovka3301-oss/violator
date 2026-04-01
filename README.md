# Violator - LTE Channel 1, 3 and 7 Pulse Train Detector

![Logo](logo.png)

## Description

**Violator** is a specialized RF spectrum analysis tool designed for detecting and hunting illegal pulse train transmissions across UK/NL LTE uplink bands.

Built for RF security researchers and spectrum enforcement, this program scans 200 KHz blocks across LTE Bands 1, 3, and 7 (1710-1785 MHz, 1920-1980 MHz, 2500-2570 MHz) using intelligent variance-based detection to identify intermittent pulse signals between 100-300 KHz width.

Unlike standard spectrum analyzers that use simple RMS thresholding, this tool employs multi-criteria analysis (variance, duty cycle, and pulse width) to filter out continuous legitimate transmissions and flag suspicious intermittent pulse trains that may indicate:

- Unauthorized repeaters or boosters
- Illegal signal jamming equipment
- Covert transmission devices
- Rogue IoT transmitters
- Unlicensed spectrum users

### Key Capabilities

| Feature | Specification |
|---------|--------------|
| **Scan Range** | 205 MHz (UK/NL LTE uplink) |
| **Block Size** | 200 KHz |
| **Pulse Width Detection** | 100-300 KHz |
| **FFT Size** | 8192 points |
| **Sample Rate** | 16 MS/s |
| **Detection Method** | Variance + Duty Cycle Analysis |
