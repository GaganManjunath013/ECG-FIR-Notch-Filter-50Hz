# Suppression of 50 Hz power-line interference using an FIR notch filter

V Semester, A Section, ECE, NIE Mysuru, 2026-27
Submitted to: Dr. Ashok K

Team 2
- Gagan Manjunath (4NI24EC047)
- Manoj Girish Bhat (4NI24EC071)
- B Srivatsa Joshi (4NI24EC026)

## Data
PhysioNet ECG-ID Database, Person_25, record rec_1 (ECG lead I), 500 Hz, 20 s.
https://physionet.org/content/ecgiddb/1.0.0/Person_25/

## How to run
Open MATLAB in this folder and run `ecg_fir_notch`. The Signal Processing Toolbox is needed.

## Files
- `ecg_fir_notch.m` : MATLAB program
- `data/` : ECG recording
- `results/` : plots and command window output
- `ECG_FIR_Notch_50Hz_Report.pdf` : report

## Result
A Hamming window FIR notch filter of order N = 200 with a 45-55 Hz stop band gives 48.1 dB
attenuation at 50 Hz. The 50 Hz peak in the recording reduces by 49.9 dB and the R peak
amplitude changes by only 0.49 %.
