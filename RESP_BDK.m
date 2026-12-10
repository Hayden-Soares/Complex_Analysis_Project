clear;
close all;
clc;

%% 1. Load respiratory data

S = load('RESP.mat');

Fs = 100;

airflow = double(S.airflow(:).');
thorax = double(S.thorax(:).');


%% 2. Select the signal and time interval

% Analyze 120 seconds
Duration = 120;
S = 1; % starting point

M = min(length(airflow), Duration*Fs); % choose how we want to present the data.
% M = length(airflow);

x = airflow(S:M);
xx = thorax(S:M);

% Remove the mean
x = x - mean(x);
xx = xx - mean(xx);

% Time axis
t = (S-1:M-1)/Fs;


%% 3. BK decomposition parameters

pass = 3;
over = 16;
D = 5;
epsilon = 1e-4;
IFmethod = 3;
Carrier = 5;


%% 4. Preprocessing

% Construct the analytic signal
y = hilbert(x);
yy = hilbert(xx);

% Add a carrier wave, in order to "enhance" homomorphicity
y = y .* exp(1i*2*pi*Carrier*t);
yy = yy .* exp(1i*2*pi*Carrier*t);

% Conjugate reflection to reduce boundary effects
y = [y fliplr(conj(y))];
yy = [yy fliplr(conj(yy))];

% Project onto nonnegative frequencies
mask = [ones(S,M), zeros(S,M)];

f = ifft(fft(y).*mask);
ff = ifft(fft(yy).*mask);


%% 5. Perform BK decomposition

[High, Low, B, G, B_phase, B_phase_der, B_prod] = ...
    BKdecomp(f, pass, length(f), over, ...
              D, epsilon, IFmethod);


[High2, Low2, B2, G2, B_phase2, B_phase_der2, B_prod2] = ...
    BKdecomp(ff, pass, length(ff), over, ...
    D, epsilon, IFmethod);

%% 6. Extract the BK components

% Factor used to remove the carrier wave
undoCarrier = exp(-1i*2*pi*Carrier*t);

% Initial low-frequency term
L1 = Low(1,S:M) .* undoCarrier;
L2 = Low2(1,S:M) .* undoCarrier;

% First oscillatory component
C1 = B_prod(1,S:M) .* Low(2,S:M) .* undoCarrier;
C11 = B_prod2(1,S:M) .* Low2(2,S:M) .* undoCarrier;

% Second oscillatory component
C2 = B_prod(2,S:M) .* Low(3,S:M) .* undoCarrier;
C22 = B_prod2(2,S:M) .* Low2(3,S:M) .* undoCarrier;

% Remaining residual
R = B_prod(3,S:M) .* G(3,S:M) .* undoCarrier;
R2 = B_prod2(3,S:M) .* G2(3,S:M) .* undoCarrier;


%% 7. Plot decomposition results

figure('Name','BK Decomposition of Airflow', ...
       'Color','w');

subplot(4,1,1);
plot(t,x,'k','LineWidth',1);
title('Original Airflow (Mean Removed)');
ylabel('a.u.');
axis tight;

subplot(4,1,2);
plot(t,real(C1),'k','LineWidth',1);
title('First BK Component: B1 L2');
ylabel('a.u.');
axis tight;

subplot(4,1,3);
plot(t,real(C2),'k','LineWidth',1);
title('Second BK Component: B1 B2 L3');
ylabel('a.u.');
axis tight;

subplot(4,1,4);
plot(t,real(R),'k','LineWidth',1);
title('Residual: B1 B2 B3 G3');
ylabel('a.u.');
xlabel('Time (s)');
axis tight;

% Synchronize horizontal axes
linkaxes(findall(gcf,'Type','axes'),'x');

sgtitle('BK Decomposition of Airflow');


figure('Name','BK Decomposition of thorax', ...
    'Color','w');

subplot(4,1,1);
plot(t,xx,'k','LineWidth',1);
title('Original thorax (Mean Removed)');
ylabel('a.u.');
axis tight;

subplot(4,1,2);
plot(t,real(C11),'k','LineWidth',1);
title('First BK Component: B1 L2');
ylabel('a.u.');
axis tight;

subplot(4,1,3);
plot(t,real(C22),'k','LineWidth',1);
title('Second BK Component: B1 B2 L3');
ylabel('a.u.');
axis tight;

subplot(4,1,4);
plot(t,real(R2),'k','LineWidth',1);
title('Residual: B1 B2 B3 G3');
ylabel('a.u.');
xlabel('Time (s)');
axis tight;

% Synchronize horizontal axes
linkaxes(findall(gcf,'Type','axes'),'x');

sgtitle('BK Decomposition of thorax');

%% 8. Plot waveform, AM and IF for each BK component

Components = {C1, C2, C11, C22};

Names = {'Airflow - Component 1', ...
    'Airflow - Component 2', ...
    'Thorax - Component 1', ...
    'Thorax - Component 2'};

for k = 1:4

    C = Components{k};

    % Calculate instantaneous amplitude
    AM = abs(C);

    % Calculate instantaneous phase
    phase = unwrap(angle(C));

    % Calculate instantaneous frequency
    IF = gradient(phase) * Fs / (2*pi);

    % Remove unreliable IF where amplitude is near zero
    IF(AM < 0.01*max(AM)) = NaN;

    figure('Name', Names{k}, 'Color', 'w');

    % Panel 1: Oscillatory component
    subplot(1,3,1);
    plot(t, real(C), 'r', 'LineWidth', 1.5);
    title('BK Component');
    xlabel('Time (s)');
    ylabel('Amplitude (a.u.)');
    axis tight;
    grid on;

    % Panel 2: Instantaneous amplitude
    subplot(1,3,2);
    plot(t, AM, 'r', 'LineWidth', 1.5);
    title('Instantaneous Amplitude');
    xlabel('Time (s)');
    ylabel('Amplitude (a.u.)');
    axis tight;
    grid on;

    % Panel 3: Instantaneous frequency
    subplot(1,3,3);
    plot(t, IF, 'b', 'LineWidth', 1.5);
    title('Instantaneous Frequency');
    xlabel('Time (s)');
    ylabel('Frequency (Hz)');
    axis tight;
    grid on;

    linkaxes(findall(gcf,'Type','axes'),'x');

    sgtitle(Names{k});

end

%% Calculate the similarity between AM of airflow and thorax at the first component

AM_air = abs(C1);
AM_thorax = abs(C11);

AM_air = AM_air/max(AM_air);
AM_thorax = AM_thorax/max(AM_thorax); % normalize them for convenience.

figure;
plot(t,AM_air,'b','LineWidth',1.5);
hold on;
plot(t,AM_thorax,'r','LineWidth',1.5);

legend('Airflow','Thorax');
xlabel('Time (s)');
ylabel('Normalized Amplitude');
title('Comparison of Instantaneous Amplitude');
grid on;

rho = corrcoef(AM_air,AM_thorax); % calculate the Pearson correlation
disp(rho(1,2));

%% IF 

IF_air1 = gradient(unwrap(angle(C1)))*Fs/(2*pi);
IF_thorax1 = gradient(unwrap(angle(C11)))*Fs/(2*pi);

figure;
plot(t,IF_air1,'b','LineWidth',1.5);
hold on;
plot(t,IF_thorax1,'r','LineWidth',1.5);

legend('Airflow Component 1','Thorax Component 1');

xlabel('Time (s)');
ylabel('Instantaneous Frequency (Hz)');
title('Comparison of Respiratory Frequency');

xlim([5 115]);
ylim([0 0.5]);
grid on;

