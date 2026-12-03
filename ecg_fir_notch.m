%% Suppression of 50 Hz power-line interference using an FIR notch filter
%  Team 2 : Gagan Manjunath (4NI24EC047), Manoj Girish Bhat (4NI24EC071),
%           B Srivatsa Joshi (4NI24EC026)
%  Data   : https://physionet.org/content/ecgiddb/1.0.0/Person_25/  (record rec_1)
%  Needs the Signal Processing Toolbox. Run from the project folder.

clear; clc; close all;
set(0, 'DefaultFigureVisible', 'off');
set(0, 'DefaultAxesFontSize', 12);

here   = fileparts(mfilename('fullpath'));
outDir = fullfile(here, 'results');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end
logf = fullfile(outDir, 'console_output.txt');
if exist(logf, 'file')
    delete(logf);
end
diary(logf); diary on;

red   = [0.75 0.10 0.10];
blue  = [0.10 0.30 0.70];
set(0, 'DefaultAxesXColor', 'k', 'DefaultAxesYColor', 'k', 'DefaultTextColor', 'k');

%% ---------- 1. load the ECG record ----------
fs   = 500;                              % Hz, from the .hea file
f0   = 50;
gain = 200;                              % ADU per mV

fid = fopen(fullfile(here, 'data', 'Person25_rec_1.dat'), 'r');
raw = fread(fid, [2 Inf], 'int16=>double');
fclose(fid);

x = raw(1,:).' / gain;
x = x - mean(x);
L = numel(x);
t = (0:L-1).' / fs;

fprintf('---- INPUT SIGNAL ----\n');
fprintf('Record: %d samples, fs = %d Hz, duration = %.1f s\n', L, fs, L/fs);
fprintf('Digital frequency of the mains: w0 = 2*pi*%d/%d = %.4f rad/sample\n', ...
        f0, fs, 2*pi*f0/fs);

%% ---------- 2. check the 50 Hz interference ----------
[fx, Ax]   = amp_spectrum(x, fs);
q50        = find(fx >= 47 & fx <= 53);
[pk50, ip] = max(Ax(q50));
fpk        = fx(q50(ip));
nb         = fx >= 40 & fx <= 46;

fprintf('Interference peak = %.4f mV at %.2f Hz\n', pk50, fpk);
fprintf('Median floor (40-46 Hz) = %.4f mV, peak to floor ratio = %.1f\n\n', ...
        median(Ax(nb)), pk50/median(Ax(nb)));

%% ---------- 3. (a) filter design ----------
N  = 200;                                % filter order
BW = 10;
M  = N/2;

h  = design_notch(N, BW, fs, f0);
hf = fir1(N, [f0-BW/2 f0+BW/2]/(fs/2), 'stop', hamming(N+1));

fprintf('---- FILTER DESIGN ----\n');
fprintf('Filter order N = %d (%d coefficients), %g-%g Hz, Hamming window\n', ...
        N, N+1, f0-BW/2, f0+BW/2);
fprintf('Delay = %d samples = %.0f ms\n', M, 1000*M/fs);
fprintf('Max |h_own - h_fir1|   = %.3e\n', max(abs(h - hf(:))));
fprintf('Max |h[n] - h[N-n]|    = %.1e (symmetry check)\n', max(abs(h - flipud(h))));
fprintf('Sum of h[n] (DC gain)  = %.6f\n\n', sum(h));

fprintf('---- FILTER COEFFICIENTS ----\n');
hp = h;
hp(abs(hp) < 1e-12) = 0;                 % show round-off residue as zero
for n = 0:N
    fprintf('h[%3d] = %+.8f    ', n, hp(n+1));
    if mod(n, 4) == 3 || n == N
        fprintf('\n');
    end
end
fprintf('\n');

%% ---------- 4. (b) magnitude response ----------
[H, fr] = freqz(h, 1, 2^16, fs);
magdB   = 20*log10(abs(H) + eps);
att50   = magdB(find(fr >= f0, 1));
pb      = magdB(fr >= 0.5 & fr <= 40);

fprintf('---- MAGNITUDE RESPONSE ----\n');
fprintf('|H(50 Hz)| = %.2f dB (linear gain %.4f)\n', att50, 10^(att50/20));
fprintf('|H(%.2f Hz)| = %.1f dB (at the measured peak)\n', fpk, magdB(find(fr >= fpk, 1)));
fprintf('Gain over 0.5-40 Hz : min %.4f dB, max %.4f dB\n', min(pb), max(pb));
fprintf('Notch width : %.2f Hz at -3 dB, %.2f Hz at -20 dB, %.2f Hz at -40 dB\n\n', ...
        stopwidth(h, fs, -3), stopwidth(h, fs, -20), stopwidth(h, fs, -40));

fig = figure('Position', [50 50 1200 800]);
subplot(2,2,1);
stem(0:N, h, 'Color', blue, 'Marker', 'none'); grid on;
title('Impulse response h[n], order N = 200'); xlabel('n'); ylabel('h[n]');
subplot(2,2,2);
plot(fr, magdB, 'Color', blue, 'LineWidth', 1.2); grid on; ylim([-80 5]);
title('Magnitude response (full band)'); xlabel('Frequency (Hz)'); ylabel('|H| (dB)');
subplot(2,2,3);
plot(fr, magdB, 'Color', blue, 'LineWidth', 1.5); grid on; xlim([35 65]); ylim([-80 5]); hold on;
xline(f0, 'r--', '50 Hz'); yline(-3, 'k:'); yline(-20, 'k:');
title(sprintf('Zoom near 50 Hz: %.1f dB at 50 Hz', att50));
xlabel('Frequency (Hz)'); ylabel('|H| (dB)');
subplot(2,2,4);
plot(fr, abs(H), 'Color', blue, 'LineWidth', 1.5); grid on; xlim([0 100]); ylim([0 1.1]); hold on;
xline(f0, 'r--');
title('Linear magnitude, 0-100 Hz'); xlabel('Frequency (Hz)'); ylabel('|H|');
sgtitle('FIR notch filter (N = 200, stop-band 45-55 Hz, Hamming)');
savefig_png(fig, fullfile(outDir, 'fig1_filter_design.png'));

%% ---------- 5. (c) filtering ----------
y_man = fir_manual(h, x);
y     = filter(h, 1, x);
ya    = [y(M+1:end); zeros(M,1)];        % remove the delay of M = N/2 samples

X  = fft(x);                             % reference: 49-51 Hz removed in the DFT domain
kf = (0:L-1).' * fs/L;
kf(kf > fs/2) = kf(kf > fs/2) - fs;
X(abs(abs(kf) - f0) <= 1) = 0;
xref = real(ifft(X));

idx      = 401:L-400;                    % excludes start and end transients
[f1, A1] = amp_spectrum(x(idx),  fs);
[f2, A2] = amp_spectrum(ya(idx), fs);
a50b     = max(A1(abs(f1 - f0) <= 1));
a50a     = max(A2(abs(f2 - f0) <= 1));
rms_b    = rms(bandpass_ms(x(idx),  fs, f0));
rms_a    = rms(bandpass_ms(ya(idx), fs, f0));

fprintf('---- BEFORE AND AFTER FILTERING ----\n');
fprintf('Max |y_loops - filter()| = %.3e\n', max(abs(y_man - y)));
fprintf('50 Hz component : before %.5f mV, after %.6f mV\n', a50b, a50a);
fprintf('Reduction of the 50 Hz peak = %.1f dB\n', 20*log10(a50b/a50a));
fprintf('Power in 49-51 Hz : before %.3e mV^2, after %.3e mV^2\n', rms_b^2, rms_a^2);
fprintf('Reduction of the 49-51 Hz power = %.1f dB\n\n', 20*log10(rms_b/rms_a));

%% ---------- 6. (d) distortion ----------
[~, locR] = findpeaks(xref, 'MinPeakHeight', 0.5*max(xref(idx)), ...
                      'MinPeakDistance', round(0.4*fs));
locR = locR(locR >= idx(1) & locR <= idx(end));
nr   = norm(ya(idx) - xref(idx)) / norm(xref(idx));

fprintf('---- DISTORTION ----\n');
fprintf('R peaks detected = %d, mean heart rate = %.1f bpm\n', ...
        numel(locR), 60*fs/mean(diff(locR)));
fprintf('R-peak amplitude : reference %.4f mV, filtered %.4f mV\n', ...
        mean(xref(locR)), mean(ya(locR)));
fprintf('Change in R-peak amplitude = %.2f %%\n', 100*(mean(ya(locR))/mean(xref(locR)) - 1));
fprintf('Normalised RMS error = %.2f %%\n', 100*nr);
fprintf('Correlation coefficient = %.5f\n\n', corr(ya(idx), xref(idx)));

k0 = find(t >= 4, 1);
k1 = find(t >= 9, 1);
fig = figure('Position', [50 50 1200 800]);
subplot(3,1,1);
plot(t(k0:k1), x(k0:k1), 'Color', red); grid on; xlim([4 9]);
title('Raw ECG with 50 Hz interference'); ylabel('mV');
subplot(3,1,2);
plot(t(k0:k1), ya(k0:k1), 'Color', blue); grid on; xlim([4 9]);
title('After the FIR notch filter (delay removed)'); ylabel('mV');
kk = find(t >= locR(5)/fs - 0.25, 1) : find(t >= locR(5)/fs + 0.35, 1);
subplot(3,1,3);
plot(t(kk), x(kk), 'Color', red, 'LineWidth', 1); hold on;
plot(t(kk), ya(kk), 'Color', blue, 'LineWidth', 2);
plot(t(kk), xref(kk), 'k--', 'LineWidth', 1);
grid on; xlabel('Time (s)'); ylabel('mV');
legend('raw', 'filtered', 'ideal reference', 'Location', 'northeast');
title('One heart beat (zoom)');
savefig_png(fig, fullfile(outDir, 'fig2_time_domain.png'));

fig = figure('Position', [50 50 1200 650]);
subplot(1,2,1);
plot(f1, 20*log10(A1+eps), 'Color', red); hold on;
plot(f2, 20*log10(A2+eps), 'Color', blue);
grid on; xlim([0 150]); xline(f0, 'k--');
legend('before', 'after', '50 Hz', 'Location', 'northeast');
xlabel('Frequency (Hz)'); ylabel('Amplitude (dB re 1 mV)'); title('ECG spectrum, 0-150 Hz');
subplot(1,2,2);
plot(f1, 20*log10(A1+eps), 'Color', red, 'LineWidth', 1.3); hold on;
plot(f2, 20*log10(A2+eps), 'Color', blue, 'LineWidth', 1.3);
grid on; xlim([40 60]); xline(f0, 'k--');
legend('before', 'after', 'Location', 'northeast');
xlabel('Frequency (Hz)'); ylabel('Amplitude (dB re 1 mV)');
title(sprintf('Zoom at 50 Hz: %.1f dB reduction', 20*log10(a50b/a50a)));
savefig_png(fig, fullfile(outDir, 'fig3_spectra.png'));

%% ---------- 7. values for the manual calculations ----------
fprintf('---- DATA FOR MANUAL CALCULATIONS ----\n');
wc1 = 2*pi*(f0 - BW/2)/fs;
wc2 = 2*pi*(f0 + BW/2)/fs;
fprintf('wc1 = %.5f rad, wc2 = %.5f rad\n', wc1, wc2);
for m = 1:3
    hd = -(sin(wc2*m) - sin(wc1*m)) / (pi*m);
    w  = 0.54 - 0.46*cos(2*pi*(M+m)/N);
    fprintf('m = %d: hd = %.6f, w = %.6f, hd*w = %.6f, h[%d] = %.6f\n', ...
            m, hd, w, hd*w, M+m, h(M+m+1));
end
fprintf('h[0], h[1], h[2] = %.5e, %.5e, %.5e\n', h(1), h(2), h(3));
fprintf('h[100] = %.6f\n', h(M+1));
fprintf('x[0], x[1], x[2] = %.6f, %.6f, %.6f mV\n', x(1), x(2), x(3));
fprintf('y[0] = %.5e, y[1] = %.5e, y[2] = %.5e\n', y(1), y(2), y(3));

n0    = 1000;
terms = h(1:N+1) .* x(n0+1:-1:n0+1-N);
fprintf('y[%d] = sum of 201 products = %.8f, filter() = %.8f\n', n0, sum(terms), y(n0+1));
[~, ord] = sort(abs(terms), 'descend');
fprintf('Largest products:\n');
for q = 1:5
    k = ord(q) - 1;
    fprintf('   k = %3d   h = %+.6f   x = %+.6f   h*x = %+.6f\n', ...
            k, h(k+1), x(n0+1-k), terms(ord(q)));
end

w0 = 2*pi*f0/fs;
h3 = [1 -2*cos(w0) 1] / (2 - 2*cos(w0));
y3 = filter(h3, 1, x);
fprintf('Notch of order 2 : h = [%.6f %.6f %.6f]\n', h3);
fprintf('x[998], x[999], x[1000] = %.6f, %.6f, %.6f mV\n', x(999), x(1000), x(1001));
fprintf('y3[1000] = %.8f\n\n', y3(1001));

%% ---------- 8. (e) filter order and notch width ----------
orders = [50 100 200 300 400];
bws    = [2 4 6 10 16];
Tn = sweep_table(orders, repmat(10, 1, numel(orders)), x, xref, locR, idx, fs, f0);
Tb = sweep_table(repmat(200, 1, numel(bws)), bws, x, xref, locR, idx, fs, f0);

fprintf('---- EFFECT OF FILTER ORDER (stop-band width 10 Hz) ----\n');
print_table(Tn);
fprintf('---- EFFECT OF NOTCH WIDTH (N = 200) ----\n');
print_table(Tb);

T3 = metrics_row(h3(:), 2, 0, x, xref, locR, idx, fs, f0);
fprintf('---- NOTCH OF ORDER N = 2 ----\n');
fprintf('Attenuation at 50 Hz = %.1f dB\n', T3.Att50_dB);
fprintf('Gain over 0.5-40 Hz  = %.2f dB to %.2f dB\n', T3.PB_min_dB, T3.PB_max_dB);
fprintf('50 Hz reduction = %.1f dB, NRMSE = %.1f %%, R-peak change = %.1f %%\n', ...
        T3.Red50_dB, T3.NRMSE_pct, T3.Rchange_pct);

col = lines(5);
fig = figure('Position', [50 50 1250 820]);
subplot(2,2,1); hold on;
for q = 1:numel(orders)
    hq = design_notch(orders(q), 10, fs, f0);
    [Hq, fq] = freqz(hq, 1, 2^15, fs);
    plot(fq, 20*log10(abs(Hq)+eps), 'Color', col(q,:), 'LineWidth', 1.4);
end
grid on; xlim([35 65]); ylim([-80 5]);
legend(arrayfun(@(o) sprintf('N = %d', o), orders, 'Un', 0), 'Location', 'southwest');
xlabel('Frequency (Hz)'); ylabel('|H| (dB)'); title('Effect of order (stop-band 45-55 Hz)');
subplot(2,2,2); hold on;
for q = 1:numel(bws)
    hq = design_notch(200, bws(q), fs, f0);
    [Hq, fq] = freqz(hq, 1, 2^15, fs);
    plot(fq, 20*log10(abs(Hq)+eps), 'Color', col(q,:), 'LineWidth', 1.4);
end
grid on; xlim([35 65]); ylim([-80 5]);
legend(arrayfun(@(b) sprintf('BW = %d Hz', b), bws, 'Un', 0), 'Location', 'southwest');
xlabel('Frequency (Hz)'); ylabel('|H| (dB)'); title('Effect of notch width (N = 200)');
subplot(2,2,3);
plot(Tn.N, Tn.Att50_dB, 'o-', 'Color', blue, 'LineWidth', 1.5); grid on; ylim([0 70]);
xlabel('Order N'); ylabel('Attenuation at 50 Hz (dB)'); title('Attenuation against order');
subplot(2,2,4);
plot(Tb.BW_Hz, Tb.NRMSE_pct, 's--', 'Color', red, 'LineWidth', 1.5); grid on;
xlabel('Stop-band width (Hz)'); ylabel('NRMSE (%)'); title('Error against notch width');
savefig_png(fig, fullfile(outDir, 'fig4_order_bandwidth.png'));

kk  = find(t >= locR(5)/fs - 0.2, 1) : find(t >= locR(5)/fs + 0.3, 1);
y3a = [y3(2:end);0];
cfg = {[200 10], [200 16], [100 16]};
out = {y3a};
ttl = {'Filter order N = 2'};
for q = 1:numel(cfg)
    hq = design_notch(cfg{q}(1), cfg{q}(2), fs, f0);
    Mq = cfg{q}(1)/2;
    yq = filter(hq, 1, x);
    out{end+1} = [yq(Mq+1:end); zeros(Mq,1)];                      %#ok<SAGROW>
    ttl{end+1} = sprintf('N = %d, BW = %d Hz', cfg{q}(1), cfg{q}(2)); %#ok<SAGROW>
end
fig = figure('Position', [50 50 1200 750]);
for q = 1:4
    subplot(2,2,q);
    plot(t(kk), xref(kk), 'Color', [0.95 0.55 0.45], 'LineWidth', 3); hold on;
    plot(t(kk), out{q}(kk), 'Color', blue, 'LineWidth', 0.9);
    grid on; ylim([-1 2]); xlabel('Time (s)'); ylabel('mV'); title(ttl{q});
    legend('ideal reference', 'filtered', 'Location', 'northeast');
end
savefig_png(fig, fullfile(outDir, 'fig5_qrs_distortion.png'));

[gd, fg] = grpdelay(h, 1, 4096, fs);
fig = figure('Position', [50 50 1000 400]);
subplot(1,2,1);
plot(fg, gd, 'Color', blue, 'LineWidth', 1.8); grid on; ylim([0 M+20]);
xlabel('Frequency (Hz)'); ylabel('Samples');
title(sprintf('Group delay = %d samples (%.0f ms)', M, 1000*M/fs));
subplot(1,2,2);
zplane(h(2:end-1).', 1);                 % h[0] = h[N] = 0
title('Pole-zero plot (zeros)');
savefig_png(fig, fullfile(outDir, 'fig6_delay_zplane.png'));

diary off;

%% ---------- local functions ----------

% window-method band-stop FIR of order N, unity gain at DC
function h = design_notch(N, BW, fs, f0)
    M   = N/2;
    n   = (0:N).';
    m   = n - M;
    wc1 = 2*pi*(f0 - BW/2)/fs;
    wc2 = 2*pi*(f0 + BW/2)/fs;
    hd  = -(sin(wc2*m) - sin(wc1*m)) ./ (pi*m);
    hd(M+1) = 1 - (wc2 - wc1)/pi;
    w = 0.54 - 0.46*cos(2*pi*n/N);
    h = hd .* w;
    h = h / sum(h);                      % unity gain at DC
end

% FIR difference equation with zero initial conditions
function y = fir_manual(h, x)
    L = numel(x);
    K = numel(h);
    y = zeros(L,1);
    for n = 1:L
        acc = 0;
        for k = 1:min(n,K)
            acc = acc + h(k)*x(n-k+1);
        end
        y(n) = acc;
    end
end

% single-sided amplitude spectrum (Hann window)
function [f, A] = amp_spectrum(s, fs)
    s = s(:);
    L = numel(s);
    w = hann(L);
    S = fft((s - mean(s)) .* w);
    A = 2*abs(S(1:floor(L/2)+1)) / sum(w);
    f = (0:floor(L/2)).' * fs/L;
end

% 49-51 Hz component of a signal
function r = bandpass_ms(s, fs, f0)
    L = numel(s);
    S = fft(s(:) - mean(s));
    k = (0:L-1).' * fs/L;
    k(k > fs/2) = k(k > fs/2) - fs;
    S(abs(abs(k) - f0) > 1) = 0;
    r = real(ifft(S));
end

% notch width at a given level (dB)
function bw = stopwidth(h, fs, thr)
    [H, f] = freqz(h, 1, 2^16, fs);
    m = 20*log10(abs(H) + eps);
    q = find(m < thr & f > 20 & f < 80);
    if isempty(q)
        bw = NaN;
    else
        bw = f(q(end)) - f(q(1));
    end
end

% performance table for a list of designs
function T = sweep_table(Ns, BWs, x, xref, locR, idx, fs, f0)
    T = table();
    for q = 1:numel(Ns)
        h = design_notch(Ns(q), BWs(q), fs, f0);
        T = [T; metrics_row(h, Ns(q), BWs(q), x, xref, locR, idx, fs, f0)]; %#ok<AGROW>
    end
end

% performance measures of one filter
function R = metrics_row(h, N, BW, x, xref, locR, idx, fs, f0)
    M = N/2;
    [H, f] = freqz(h, 1, 2^16, fs);
    m  = 20*log10(abs(H) + eps);
    y  = filter(h, 1, x);
    ya = [y(M+1:end); zeros(M,1)];
    [f1, A1] = amp_spectrum(x(idx),  fs);
    [f2, A2] = amp_spectrum(ya(idx), fs);
    a_b = max(A1(abs(f1 - f0) <= 1));
    a_a = max(A2(abs(f2 - f0) <= 1));
    pb  = m(f >= 0.5 & f <= 40);
    R = table(N, BW, -m(find(f >= f0, 1)), min(pb), max(pb), 1000*M/fs, 20*log10(a_b/a_a), ...
              100*norm(ya(idx) - xref(idx))/norm(xref(idx)), ...
              100*(mean(ya(locR))/mean(xref(locR)) - 1), ...
              'VariableNames', {'N', 'BW_Hz', 'Att50_dB', 'PB_min_dB', 'PB_max_dB', ...
                                'Delay_ms', 'Red50_dB', 'NRMSE_pct', 'Rchange_pct'});
end

% print a performance table
function print_table(T)
    fprintf('   N  BW(Hz)  Att50(dB)  PBmin(dB)  Delay(ms)  Red50(dB)  NRMSE(%%)  Rchange(%%)\n');
    for i = 1:height(T)
        fprintf('%4d  %6d  %9.1f  %9.3f  %9d  %9.1f  %8.2f  %+10.2f\n', ...
                T.N(i), T.BW_Hz(i), T.Att50_dB(i), T.PB_min_dB(i), T.Delay_ms(i), ...
                T.Red50_dB(i), T.NRMSE_pct(i), T.Rchange_pct(i));
    end
    fprintf('\n');
end

% save a figure as PNG
function savefig_png(fig, file)
    exportgraphics(fig, file, 'Resolution', 170);
    close(fig);
end
