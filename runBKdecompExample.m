% Example: run the Blaschke decomposition on a signal from Database.
% Edit dataFile and signalName to select a different signal.
dataFile = 'Database/CARD.mat';
signalName = 'ecg'; % CARD: ecg or ppg; RESP: airflow or thorax
fs = []; % Sampling rate in Hz, if known

data = load(dataFile, signalName);
if ~isfield(data, signalName)
    error('Signal "%s" was not found in %s.', signalName, dataFile);
end

x = data.(signalName);
if ~isvector(x) || ~isreal(x)
    error('The selected signal must be a real-valued vector.');
end
x = x(:).';
x = x - mean(x);

% Form the analytic signal with an FFT
n = numel(x);
analyticMask = zeros(1, n);
if mod(n, 2) == 0
    analyticMask([1, n/2 + 1]) = 1;
    analyticMask(2:n/2) = 2;
else
    analyticMask(1) = 1;
    analyticMask(2:(n + 1)/2) = 2;
end
f = ifft(fft(x) .* analyticMask);   % f = x + i*Hx, length n

pass = 3;
over = 16;
D = 1;
threshold = 1e-4;
IFmethod = 2;

[High, Low, B, G, B_phase, B_phase_der, B_prod] = ...
    BK_decomp(f, pass, length(f), over, D, threshold, IFmethod);

% ---- Plot settings (edit these) ----
k           = 1;       % which Blaschke iteration to show (1 = first factorization)
windowSec   = 10;      % seconds to show (used if fs is known)
windowSamp  = 2000;    % samples to show (used if fs is empty)
startIdx    = 1;       % where the window starts
lineWidth   = 0.75;

if isempty(fs)
    t = 1:n;
    axisLabel = 'Sample';
    winLen = windowSamp;
else
    t = (0:n-1) / fs;
    axisLabel = 'Time (s)';
    winLen = round(windowSec * fs);
end
idx = startIdx : min(startIdx + winLen - 1, n);

% At iteration k, getBG factors High(k,:) = B(k,:) .* G(k,:)
Fk = High(k, 1:n);
Gk = G(k, 1:n);
Bk = B(k, 1:n);

% Phases, all shifted to start at 0 so they are easy to compare
phaseF = unwrap(angle(Fk));  phaseF = phaseF - phaseF(1);
phaseG = unwrap(angle(Gk));  phaseG = phaseG - phaseG(1);
phaseB = B_phase(k, 1:n);    phaseB = phaseB - phaseB(1);   % from getPhase (follows IFmethod)

sig    = {Fk, Gk, Bk};
phases = {phaseF, phaseG, phaseB};
names  = {'F', 'G', 'B'};
cRe = [0.00 0.45 0.74];
cIm = [0.85 0.33 0.10];
gray = [0.6 0.6 0.6];

figure('Units', 'normalized', 'Position', [0.05 0.05 0.9 0.85], 'Color', 'w');
tl = tiledlayout(3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
timeAxes = gobjects(3, 2);   % the tiles that share the time axis

for r = 1:3
    s = sig{r};

    % Column 1: real and imaginary parts vs time
    ax = nexttile;
    plot(t(idx), real(s(idx)), 'Color', cRe, 'LineWidth', lineWidth); hold on
    plot(t(idx), imag(s(idx)), 'Color', cIm, 'LineWidth', lineWidth);
    title([names{r} ' on the real axis']);
    box off
    if r == 1, legend('Re', 'Im', 'Location', 'northeast', 'Box', 'off'); end
    timeAxes(r, 1) = ax;

    % Column 2: trajectory in the complex plane
    nexttile;
    plot(real(s(idx)), imag(s(idx)), 'k', 'LineWidth', lineWidth); hold on
    xline(0, ':', 'Color', gray);
    yline(0, ':', 'Color', gray);
    axis equal
    xlabel('Re'); ylabel('Im');
    title([names{r} ' in the complex domain']);
    box off

    % Column 3: phase vs time
    ax = nexttile;
    plot(t(idx), phases{r}(idx), 'k', 'LineWidth', lineWidth);
    title(['Phase of ' names{r}]);
    ylabel('rad');
    box off
    timeAxes(r, 2) = ax;
end

% Shared time axis for the six time-based tiles
linkaxes(timeAxes(:), 'x');
xlim(timeAxes(3, 2), [t(idx(1)) t(idx(end))]);
for r = 1:2
    set(timeAxes(r, :), 'XTickLabel', []);   % label only the bottom row
end
xlabel(timeAxes(3, 1), axisLabel);
xlabel(timeAxes(3, 2), axisLabel);