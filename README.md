# BeamScout: LFM vs m-sequence as a drone ID

MATLAB simulation for the COE498 capstone project **BeamScout**, a ground station that finds and tracks a cooperative UAV using directional antennas at 2.4 GHz.

## Objective

The drone continuously transmits a known preamble that serves as its **ID**. The ground station must detect this ID, confirm that it belongs to our drone, and measure its power to find the drone's direction.

This simulation compares two ways of generating the ID, under the same conditions, to choose one:

- **LFM chirps:** 8 chirps, each with a known cyclic shift
- **m-sequence:** a 127-chip sequence sent with BPSK and repeated 8 times

## Decision

**The m-sequence was selected.** It performed better than or equal to LFM in every performance test. Its weakness, sensitivity to frequency offset, is handled by a search over three frequencies.

## Main settings

| Parameter | Value | Type |
|---|---|---|
| Bandwidth / chip rate | 500 kHz | decision |
| LFM spreading factor | 7 (128 samples per chirp) | decision |
| m-sequence | 127 chips, x^7 + x + 1 | decision |
| Repeats per capture | 8 (about 2 ms) | decision |
| Carrier used for the offset calculation | 2.4 GHz | assumption |
| Oscillator tolerance | 0.5 ppm per board (seller's value, to be measured) | assumption |
| Maximum offset between the boards | 2.4 kHz | calculated |
| Antennas | two, 15° beamwidth, pointed at ±7.5° | decision |

## Results

| Test | LFM | m-sequence |
|---|---|---|
| Detection at -16 dB SNR | 0.40 | **0.80** |
| Detection at 11 dB and 31 dB SNR | 1.00 | 1.00 |
| Detection with Wi-Fi bursts, -20 dB SIR | 0.30 | **0.61** |
| False alarms with Wi-Fi, score threshold | 0.4% or less | 0.4% or less |
| Correct ID, lowest score | 0.73 | **0.82** |
| Different ID, highest score | 0.26 | 0.28 |
| Processing time per capture (laptop) | 0.56 ms | **0.35 ms** |
| Angle error at 10 dB SNR | 0.11° | 0.10° |

The expected SNR at 3 km is about 31 dB, or about 11 dB after 20 dB of fading. Both techniques reach full detection there, so the better sensitivity of the m-sequence is a safety margin.

### 1. ID generation

![LFM ID](images/LFM_generation.png)

Each LFM chirp starts at a frequency set by its shift, rises to +250 kHz, jumps to -250 kHz and continues.

![The 8 chirps](images/LFM_8_chirps.png)

The same ID with one color per chirp. The number above each chirp is its shift.

![m-sequence ID](images/m-sequence_generation.png)

The autocorrelation of the m-sequence is 127 when aligned and -1 at every other shift.

### 2. Effect of the frequency offset

![Effect of the offset](images/Effect_of_the_offset.png)

An offset moves the LFM peak but reduces the m-sequence peak. The frequency search restores it.

![Peak position against offset](images/Peak_position_against_offset.png)

Without noise or delay, a larger offset moves the LFM peak further while its height stays almost the same.

### 3. Detection threshold

![Noise peaks and thresholds](images/Noise_peaks_and_thresholds.png)

Each receiver is tested with noise only. The threshold (red line) is set so that only 1% of the noise peaks exceed it.

### 4. Detection probability

![Detection probability](images/Detection_probability.png)

False alarm probability of 1%, random offset up to 2.4 kHz and random delay.

### 5. Wi-Fi interference

Wi-Fi is modeled as strong noise bursts (50% activity, 0.3 ms average duration, 1000 trials per level).

| SIR (dB) | LFM | m-sequence | False alarms, fixed threshold | False alarms, score (LFM / m-seq) |
|---|---|---|---|---|
| -24 | 0.04 | 0.10 | 100% | 0.1% / 0.4% |
| -20 | 0.30 | 0.61 | 100% | 0.3% / 0.2% |
| -16 | 0.93 | 0.99 | 100% | 0.1% / 0.3% |
| -12 | 1.00 | 1.00 | 100% | 0.1% / 0.1% |
| -8 | 1.00 | 1.00 | 100% | 0.1% / 0.0% |
| -4 | 1.00 | 1.00 | 100% | 0.3% / 0.2% |
| 0 | 1.00 | 1.00 | 100% | 0.2% / 0.4% |

A threshold set from quiet noise fails when Wi-Fi is present. The receiver therefore uses a **score**: the correlation peak divided by the strength of the received signal.

### 6. Following a changing offset

![Offset tracking](images/Offset_tracking.png)

The receiver estimates the offset again at each capture. It kept the ID in all 200 captures at 0 dB SNR.

## How to run

1. Open `BeamScout_LFM_vs_mseq.m` in MATLAB.
2. Press **Run**.

No toolbox is required. All settings are in Section 1. Reduce `numNoise`, `numTrials` and `nW` for a quick run.

| Section | Purpose |
|---|---|
| 1 | Variables |
| 2, 3 | Generate the LFM and m-sequence IDs |
| 4 | Effect of the offset on one capture |
| 5 | Detection thresholds from noise |
| 6 | Detection probability against SNR |
| 7 | Wi-Fi interference |
| 8 | Rejection of a different ID |
| 9 | Following a changing offset |
| 10 | Processing time |
| 11 | Angle error with two antennas |

## Limitations

- The 0.5 ppm tolerance must be confirmed by measuring the two boards. With a much larger offset, the m-sequence needs more frequency trials and LFM becomes the alternative.
- Wi-Fi is a simplified model, not a recorded signal.
- The antennas are ideal and perfectly matched. A 1 dB mismatch would add about 0.6° of error.
- Reflections are not included.
- Processing time must be measured again on the Raspberry Pi.
