clear; clc; close all; % clear: deletes old variables, clc: clears the command window, close all; closes old figures
rng(1);           % makes the  random numbers the same in every run, so the results are repeatable

%% Section 1: Variables
B = 500e3;        % 500 kHz bandwidth
SF = 7;           % spreading factor = 7, so 2^7=128 samples per chirp
m = 7;            % 7 stages so 2^7-1 = 127 chips
tapOwn = 1;       % our polynomial: x^7+x+1
tapOther = 3;     % another drone: x^7+x^3+1
R = 8;            % 8 repeats in one capture
ID = [25 90 7 64 33 101 12 55];         % (8 LFM shifts) should be a whole number from 0 to 127, should be 8 chirps long, should be irregular.the number represents the shift amount so that its starting frequency is (shift/128 - 1/2)*500kHz
IDother = [70 3 118 41 99 20 83 110];   % another drone's shifts
fStep = 2e3;      % distance between offset guesses
Pfa = 0.01;       % probability of false alarm, 1% false alarm accepted
HPBW = 15;        % beamwidth of each of 2 antennas
squint = HPBW/2;  % it is the angle between the centre line of the GS and the direction each antrenna points. one points 7.5deg to the left and the other 7.5deg to the right so there is 15deg between them

fc = 2.4e9;       % carrier frequency (Hz)
ppm = 0.5;        % oscillator error of one board (frequency stability for the oscillator used on PLUTO +)
driftHz = 200;    % offset change between captures (because the offset is not constant, the boards warm up and the temperature changes, so  their oscillators move slightly)
SNRdB = [-18:2:-4 11 31];  % list of SNR values to test, to find where each method starts to fail. knowing that our expected value at 3km is 31 dB
numNoise = 2000;  % (how many time to repeat the experiment) noise-only tests for the threshold with no drone and the highest peak will be recorder each time. this shows how high noise can reach by chance
numTrials = 300;  % tests with the drone present (at each SNR there will be 300 captures each with a new random delay, offset and noise, counts and detections
fs = B;           % one sample per chip
N  = 2^SF;        % number of samples = 128 (for LFM)
L = 2^m - 1;      % 127 (for m-sequence)
fMax = 2*ppm*1e-6*fc;  % 2 boards x 0.5 ppm x 2.4 GHz = 2.4 kHz calculated frequency offset based on the pluto+ info
fprintf('Worst-case offset between the two boards: %.1f kHz\n', fMax/1e3);
fprintf('Capture length: LFM %.2f ms, m-sequence %.2f ms\n\n', R*N/fs*1e3, R*L/fs*1e3);


%% Section 2: Generate the LFM ID 
n = (0:N-1).';    % sample numbers, as a column (list from 0 to 127)
upchirp = exp(1j*2*pi*( n.^2/(2*N) - n/2));  % basic chirp: -B/2 up to +B/2 (the basic chirp rising from -250 kHz to +250 kHz)
txLFM = makeLFM(upchirp, ID);   % 8 shifted chirps in a row

figure('Name', 'LFM generation');
subplot(2,1,1); plot(n/fs*1e3, real(upchirp)); grid on
xlabel('time (ms)'); ylabel('real part'); title('One basic chirp');
subplot(2,1,2);
fInst = mod(reshape(n + ID, [], 1), N)*B/N - B/2; %frequency of every sample
plot((0:R*N-1)/fs*1e3, fInst/1e3, '.'); grid on
xlabel('time (ms)'); ylabel('frequence (kHz)');
title(['LFM ID = [' num2str(ID) ']']);
figure; hold on; grid on
tms = (0:R*N-1)/fs*1e3;
for k = 1:R
    q = (k-1)*N + (1:N);              % the 128 samples of chirp k
    plot(tms(q), fInst(q)/1e3, '.');  %new color each time
    xline(k*N/fs*1e3, '--');          % end of a chirp
    text(tms(q(1))+0.08, 275, num2str(ID(k)));    % its shift number
end
ylim([-300 300]); xlabel('time(ms)'); ylabel('frequency (kHz)');
title ('The 8 chirps of the LFM ID');

%% Section 3: Generate the m-sequence ID
[bits, chips] = makeMseq(m, tapOwn);  % this runs the shift register, it returns 127 bits (0/1) and 127 chips (+1/-1)
txM = repmat(chips, R, 1);           % repeats the 127 chips 8 times so 1016 samples

ac = real(ifft(abs(fft(chips)).^2));  % periodic autocorrelation (comparing the sequence with every shifted copy of itself using the FFt because  it is fast

figure('Name', 'm-sequence generation');
subplot(3,1,1); stairs(0:L-1, bits); ylim([-0.5 1.5]); grid on
xlabel('chip number'); ylabel('bit'); title('m-sequence before BPSK mapping (0 / 1)');
subplot(3,1,2); stairs(0:L-1, chips); ylim([-1.5 1.5]); grid on
xlabel('chip number'); ylabel('value'); title('m-sequence after BPSK mapping (+1 / -1)');
subplot(3,1,3); stem(0:L-1, ac, '.'); xlim([-3 L]); grid on
xlabel('shift (chips)'); ylabel('autocorrelation');
title('Peak = 127 when aligned, -1 everywhere else');
fprintf('m-sequence check: %d ones, %d zeros, peak %.0f, all other values %.0f\n\n', ...
        sum(bits), sum(bits==0), ac(1), max(ac(2:end)));

%% Section 4: One Capture - What the Offset does to each ID
trueOffset = 0.8*fMax;    %the real offset for this section and the receivers don't know it
fSearch = -fMax:fStep:fMax;     %frequencies the m-sequence receiver tries
xL = channel(txLFM, trueOffset, 0, fs);    %LFM capture at 0 dB SNR
xM = channel(txM, trueOffset, 0, fs);      % m-sequence capture at 0 dB SNR (the noise is strong as the signal
[~, mapL] = detectLFM(xL, upchirp, ID);
[~, ~, mapM0] = detectMseq(xM, chips, R, 0, fs);   %map.. is the curve in which we look for a peak, (no correctio)
[~, fHat, mapM] = detectMseq(xM, chips, R, fSearch, fs);      %fHat is the receiver's own estimate of the offset  (with frequency search)
fprintf('Section 4: true offset %.1fkHz, m-sequence receiver found %.1f kHz\n\n', trueOffset/1e3, fHat/1e3);
figure('Name', 'Effect of the offset');
subplot(3,1,1); plot(mapL); grid on; ylim([0 1.2*R*N]); ylabel('strength');
title('LFM (nothing corrected)'); xlabel('FFT position (half bins)');
subplot(3,1,2); plot(0:L-1, mapM0); grid on; ylim([0 1.2*R*L]);
ylabel('strength');
title('m-sequence, offset NOT corrected'); xlabel('delay (chips)');
subplot(3,1,3); plot(0:L-1, mapM); grid on; ylim([0 1.2*R*L]);
ylabel('strength');
title('m-sequence after the frequency search'); xlabel('delay (chips)');

figure('Name','Peak position against offset');
offsets = [0 1920 20000 60000];                 % Hz
kL = (0:numel(txLFM)-1).';   kM = (0:numel(txM)-1).';
for i = 1:4
    xa = txLFM .* exp(1j*2*pi*offsets(i)*kL/fs);     % LFM with this offset
    xb = txM   .* exp(1j*2*pi*offsets(i)*kM/fs);     % m-sequence with this offset
    [pL1, mp] = detectLFM(xa, upchirp, ID);
    pM1 = detectMseq(xb, chips, R, 0, fs);           % no correction
    [~, pos] = max(mp);
    subplot(4,1,i); plot(mp); grid on; ylim([0 1200]);
    title(sprintf('LFM, offset %.1f kHz: peak at position %d', offsets(i)/1e3, pos));
    fprintf('%5.1f kHz: LFM peak %4.0f at %2d | m-seq uncorrected %4.0f\n', ...
            offsets(i)/1e3, pL1, pos, pM1);
end


%% Section 5: Thresholds (noise only, no drone)
%how tall must a peak be before we beleive it is the drone and not noise
pL = zeros(numNoise, 1); pM = pL; pM0 = pL;    %lists to store the peaks of LFM, m-sequence with search and m-sequence without correction
for k = 1:numNoise
    pL(k)  = detectLFM (cnoise(R*N), upchirp, ID);
    w      = cnoise(R*L);
    pM(k)  = detectMseq(w, chips, R, fSearch, fs);
    pM0(k) = detectMseq(w, chips, R, 0,       fs);
end
pos = ceil((1-Pfa)*numNoise);                   % 99% of the noise peaks lie below this one
pL = sort(pL); pM = sort(pM); pM0 = sort(pM0);
thL = pL(pos); thM = pM(pos); thM0 = pM0(pos);
fprintf('Section 5: thresholds  LFM %.0f,  m-seq %.0f,  m-seq uncorrected %.0f\n\n', thL, thM, thM0);

figure('Name','Noise peaks and thresholds');
peaks  = {pL, pM, pM0};
limits = [thL, thM, thM0];
names  = {'LFM', 'm-sequence with search', 'm-sequence, not corrected'};
for i = 1:3
    subplot(3,1,i);
    histogram(peaks{i}, 40); hold on; grid on
    xline(limits(i), 'r', sprintf('threshold = %.0f', limits(i)), 'LineWidth', 2);
    xlim([80 200]);
    ylabel('number of tests'); title(names{i});
end
xlabel('highest peak from noise only');

score = @(p, x) p/(norm(x)*sqrt(numel(x)));   % 1 = perfect match
sL  = thL /(R*N);                             % thresholds as scores
sM  = thM /(R*L);
sM0 = thM0/(R*L);
fprintf('Score thresholds: LFM %.3f, m-seq %.3f, uncorrected %.3f\n\n', sL, sM, sM0);

%% Section 6: Detection Probability (random offset and delay every time
Pd = zeros(numel(SNRdB), 3);
for i = 1:numel(SNRdB)
    hits = [0 0 0];
    for k = 1:numTrials
        f  = (2*rand-1)*fMax;     % a new random offset, receivers do not know                  % new random offset, hidden from receiver
        xL = channel(txLFM, f, SNRdB(i), fs);
        xM = channel(txM,   f, SNRdB(i), fs);
        % compare each peak with its threshold
        hits = hits + [score(detectLFM(xL, upchirp, ID), xL)    > sL, ...
               score(detectMseq(xM, chips, R, fSearch, fs), xM) > sM, ...
               score(detectMseq(xM, chips, R, 0,       fs), xM) > sM0];
    end
    Pd(i,:) = hits/numTrials;    % turning counts into probabilities
end
fprintf('Section 6: detection probability\n  SNR(dB)   LFM   m-seq+search   m-seq uncorrected\n');
fprintf('  %5d    %.2f       %.2f            %.2f\n', [SNRdB.' Pd].');
figure('Name','Detection probability');
plot(SNRdB, Pd(:,1),'-o', SNRdB, Pd(:,2),'-s', SNRdB, Pd(:,3),'--x','LineWidth',1.5);
grid on; xlabel('SNR (dB)'); ylabel('probability of detection');
legend('LFM','m-seq + frequency search','m-seq, not corrected','Location','southeast');
title(sprintf('Detection, false alarm %.0f%%, random offset up to %.1f kHz', Pfa*100, fMax/1e3));
xlim([-18 -4]);

%% Section 7: WI-FI interference
duty    = 0.5;          % part of the time Wi-Fi is transmitting (assumed)
burstMs = 0.3;          % average burst length [ms] (assumed)
snrReal = 31;           % our expected SNR [dB]
SIRdB   = -24:4:0;      % drone power compared with Wi-Fi power [dB]
nW      = 1000;          % tests at each level
score   = @(p, x) p/(norm(x)*sqrt(numel(x)));    % 1 = perfect match
PdW = zeros(numel(SIRdB), 2);  FaOld = PdW;
FaNew = zeros(numel(SIRdB), 2);
for i = 1:numel(SIRdB)
    INR = snrReal - SIRdB(i);                    % Wi-Fi compared with noise
    s0 = zeros(nW,2);  s1 = s0;
    for k = 1:nW
        f  = (2*rand-1)*fMax;
        % no drone: only noise + Wi-Fi
        wL = cnoise(R*N) + wifi(R*N, fs, INR, duty, burstMs);
        wM = cnoise(R*L) + wifi(R*L, fs, INR, duty, burstMs);
        p1 = detectLFM(wL, upchirp, ID);
        p2 = detectMseq(wM, chips, R, fSearch, fs);
        s0(k,:) = [score(p1,wL), score(p2,wM)];    %scores with no drone
        FaOld(i,:) = FaOld(i,:) + [p1 > thL, p2 > thM]/nW;
        % drone + noise + Wi-Fi
        xL = channel(txLFM, f, snrReal, fs) + wifi(R*N, fs, INR, duty, burstMs);
        xM = channel(txM,   f, snrReal, fs) + wifi(R*L, fs, INR, duty, burstMs);
        s1(k,:) = [score(detectLFM(xL, upchirp, ID), xL), ...
                   score(detectMseq(xM, chips, R, fSearch, fs), xM)];
    end
    th = [sL sM];
    PdW(i,:) = mean(s1 > th);
    th = [sL sM];
    PdW(i,:)   = mean(s1 > th);      % drone present: detected
    FaNew(i,:) = mean(s0 > th);      % no drone: false alarms, new threshold
end
fprintf('Wi-Fi test\n  SIR(dB) | detection LFM m-seq | false alarms OLD | false alarms NEW\n');
fprintf('  %5d   |   %.2f  %.2f        |   %.2f  %.2f     |   %.3f  %.3f\n', ...
        [SIRdB.' PdW FaOld FaNew].');

%% Section 8: The Wrong Drone
txLFMo = makeLFM(upchirp, IDother);               % the other drone, LFM
[~, chipsO] = makeMseq(m, tapOther);              % the other drone, m-sequence
txMo = repmat(chipsO, R, 1);
sc = zeros(numTrials, 4);
for k = 1:numTrials
    f = (2*rand-1)*fMax;
    x = channel(txLFM , f, 20, fs); sc(k,1) = score(detectLFM(x, upchirp, ID), x);
    x = channel(txLFMo, f, 20, fs); sc(k,2) = score(detectLFM(x, upchirp, ID), x);
    x = channel(txM   , f, 20, fs); sc(k,3) = score(detectMseq(x, chips, R, fSearch, fs), x);
    x = channel(txMo  , f, 20, fs); sc(k,4) = score(detectMseq(x, chips, R, fSearch, fs), x);
end
fprintf('Section 8: score at 20 dB SNR (1 = perfect match)\n');
fprintf('  LFM  : ours, lowest %.2f | wrong drone, highest %.2f\n',   min(sc(:,1)), max(sc(:,2)));
fprintf('  m-seq: ours, lowest %.2f | wrong drone, highest %.2f\n\n', min(sc(:,3)), max(sc(:,4)));

%% Section 9: Tracking while the offset changes (m-sequence)
idTh   = 0.35;                                % score needed to say "our drone"
numCap = 200;                                 % captures, one after another
fTrue  = zeros(numCap,1);  fEst = fTrue;  lost = 0;
f = (2*rand-1)*fMax/2;                        % starting offset, hidden
for k = 1:numCap
    x = channel(txM, f, 0, fs);
    if k == 1
        trials = fSearch;                     % first time: full search
    else
        trials = fEst(k-1) + (-1:1)*fStep;    % then: around the last estimate   (It takes the last estimate and tries three values: 2 kHz below it, the same, and 2 kHz above it.)
    end
    [p, fEst(k)] = detectMseq(x, chips, R, trials, fs);
    lost     = lost + (score(p, x) < idTh);
    fTrue(k) = f;
    f = min(max(f + driftHz*randn, -fMax), fMax);   % the offset drifts
end
fprintf('Section 9: lost in %d of %d captures, largest offset error %.1f kHz\n\n', ...
        lost, numCap, max(abs(fTrue-fEst))/1e3);
figure('Name','Offset tracking');
plot(1:numCap, fTrue/1e3, 1:numCap, fEst/1e3, '.'); grid on
xlabel('capture number'); ylabel('offset (kHz)');
legend('true (hidden)','estimated by receiver');
title('m-sequence receiver follows the drift');

%% Section 10: Processing Time
% how long does each receiver take to check one capture
xL  = channel(txLFM, trueOffset, 0, fs);
xM  = channel(txM,   trueOffset, 0, fs);
tL  = medianTime(@() detectLFM(xL, upchirp, ID));
tMs = medianTime(@() detectMseq(xM, chips, R, fSearch, fs));
fprintf('Section 10: LFM %.2f ms | m-sequence (%d guesses) %.2f ms\n\n', ...
        tL, numel(fSearch), tMs);

%% Section 11: Two 15 deg antennas (simultaneous lobing)
%%after finding the drone, how accurately can we tell its direction
gain  = @(ang) -12*(ang/HPBW).^2;          % beam shape [dB]   (ang places the drone at a random angle between −7.5° and +7.5°)
slope = 48*squint/HPBW^2;                  % dB of difference per degree
snrList = [0 10 20];  errA = zeros(numel(snrList), 2);
for i = 1:numel(snrList)
    e = zeros(numTrials,2);
    sigma = 10^(-snrList(i)/20);           % noise strength
    for k = 1:numTrials
        ang = (2*rand-1)*HPBW/2;           % true drone angle, hidden
        f   = (2*rand-1)*fMax;
        a1 = 10^(gain(ang-squint)/20);     % signal in the right antenna   (a1 and a2 weaken the same signal differently for each antenna)
        a2 = 10^(gain(ang+squint)/20);     % signal in the left antenna
        x = channel(txLFM, f, Inf, fs);    % LFM
        [~, ~, M1] = detectLFM(a1*x + sigma*cnoise(R*N), upchirp, ID);
        [~, ~, M2] = detectLFM(a2*x + sigma*cnoise(R*N), upchirp, ID);
        [~, q] = max(M1(:)+M2(:));        %finds the ID using both antennas together, then reads both peaks at the same point. This is our "ID check and power measurement in one step"
        e(k,1) = 20*log10(M1(q)/M2(q))/slope - ang;
        x = channel(txM, f, Inf, fs);      % m-sequence
        [~, ~, ~, M1] = detectMseq(a1*x + sigma*cnoise(R*L), chips, R, fSearch, fs);
        [~, ~, ~, M2] = detectMseq(a2*x + sigma*cnoise(R*L), chips, R, fSearch, fs);
        [~, q] = max(M1(:)+M2(:));
        e(k,2) = 20*log10(M1(q)/M2(q))/slope - ang;
    end
    errA(i,:) = sqrt(mean(e.^2));
end
fprintf('Section 11: angle error (rms, degrees), %.1f dB per degree\n', slope);
fprintf('  SNR %3d dB:  LFM %.2f   m-seq %.2f\n', [snrList.' errA].');

%% Functions
function tx = makeLFM(upchirp, ID)
% it takes the basic chirp, makes 8 copies shifted and joins them into one long signal
  tx = [];
  for k = 1:numel(ID) % counts  the numbers in ID 
      tx = [tx; circshift(upchirp, -ID(k))];
  end
end

function [bits, chips] = makeMseq(m, tap)
% linear feebdack shift register for x^m + x^tap + 1
   reg = [1 zeros(1, m-1)];                %starting content anything except all 0
   L = 2^m -1;
   bits = zeros(L,1);
   for k = 1:L
       bits(k) = reg(1);                    %output = first stage
       newBit = xor(reg(1), reg(tap+1));    % feedback
       reg = [reg(2:end) newBit];           % shift left, insert the new bit
   end
   chips = 1 - 2*bits;                      % BPSK 0-> +1, 1 -> -1
end

function [peak, fHat, map, allMaps] = detectMseq(x, chips, R, fTry, fs)
%for every trial frequency: rotate back, correlate at all delays and add
%the R periods.
   L = numel(chips); F = numel(fTry); k = (0:R*L-1).';
   persistent E key           %E is the correction
   if F < 10 || isempty(key) || ~isequal(key, [fTry(:); R; L])
       Enow = exp(-1j*2*pi*k*(fTry(:).')/fs);     %correction tones, 1 column each
       if F >= 10, E = Enow; key = [fTry(:); R; L]; end
   else
       Enow = E;                       %big table is stored not rebuild
   end
   C = conj(fft(chips));
   allMaps = zeros(L,F,2);
   for h = 1:2                          % 2 sampling phases (half a chip apart)
       y = x; if h == 2, y = delaySignal(x, -0.5); end
       Y = reshape(y.*Enow, L, R, F);
       corr = abs(ifft(fft(Y, [], 1) .*C, [], 1));       %correlation at all delays at once
       allMaps(:,:,h) = reshape(sum(corr, 2), L, F);
   end
   [peak, q] = max(allMaps(:));
   [~, c, h] = ind2sub(size(allMaps), q);
   fHat = fTry(c);                            %the receiver's offset estimate
   map = allMaps(:, c, h);
end

function x = channel(tx, fOffset, SNRdB, fs)     %tx is the clean signal
%what the receiver gets: random delay, avec frequency offset, random phase
%and noise
    M = numel(tx); k = (0:M-1).';    %M is the number of samples
    d = rand*M;       %delay, including fractions of a sample
    x = delaySignal(tx, d);
    x = x .* exp(1j*2*pi*(fOffset*k/fs + rand));
    if isfinite(SNRdB)
        x = 10^(SNRdB/20)*x + cnoise(M);        % noise power 1, signal power = SNR
    end
end

function w = cnoise(M)     %creates a random noise
    w = (randn(M,1) + 1j*randn(M,1))/sqrt(2);
end

function y = delaySignal(x, d)    %moves the signal by d samples
    M = numel(x);
    q = [0:ceil(M/2)-1, -floor(M/2):-1].';
    y = ifft(fft(x) .* exp(-1j*2*pi*q*d/M));
end

function [peak, map, allMaps] = detectLFM(x, upchirp, ID)
%Dechirp + FFT + undo the ID shifts  +add. all frequency offsets are
%covered by the FFT'
    persistent idx key
    N = numel(upchirp); R = numel(ID);
    if isempty(key) || ~isequal(key, [N, ID])
        idx = zeros(2*N, R, R);
        for r = 0:R-1       % r = which chirp was cptured first
            for c = 0:R-1
                s = 2*ID(mod(c+r, R)+1);     %expected shift, in half bins
                idx(:,c+1, r+1) = mod((0:2*N-1).' + s, 2*N) + 1 + c*2*N;
            end
        end
        key = [N ID];
    end
     allMaps = zeros(2*N, R, 8);  j = 0;
    for h = [0 -0.5]                            % 2 sampling phases (half a sample apart)
        y = x;  if h ~= 0, y = delaySignal(x, h); end
        for st = 0:N/4:N-1                      % 4 possible chirp starting points
            blocks = reshape(circshift(y, -st), N, R);          %circshift(spec(:,c), -2*s) moves each peak back by its expected shift s, then total adds the 8 results. The 2 is there because positions are half steps. If the ID is ours, all 8 peaks land in the same place.
            spec   = abs(fft(blocks .* conj(upchirp), 2*N, 1));     %blocks .* conj(upchirp) cancels the frequency climb, so each chirp becomes a steady tone. blocks .* conj(upchirp) cancels the frequency climb, so each chirp becomes a steady tone.
            j = j + 1;
            allMaps(:,:,j) = reshape(sum(spec(idx), 2), 2*N, R);
        end
    end
    [peak, q] = max(allMaps(:));
    [~, r, j] = ind2sub(size(allMaps), q);
    map = allMaps(:, r, j);                     % the curve that contains the peak
end

function w = wifi(M, fs, INRdB, duty, burstMs)
    g = zeros(M,1);  pos = 1;  on = rand < duty;
    avgOn  = burstMs*1e-3*fs;
    avgOff = avgOn*(1-duty)/duty;
    while pos <= M
        if on, avg = avgOn; else, avg = avgOff; end
        len = max(1, round(-avg*log(rand)));
        g(pos:min(pos+len-1, M)) = on;
        pos = pos + len;  on = ~on;
    end
    w = 10^(INRdB/20) * g .* cnoise(M);
end

function t = medianTime(fun)
    v = zeros(200,1);
    for k = 1:200
        a = tic;  fun();  v(k) = toc(a);
    end
    t = median(v)*1e3;
end