% This file applies Fourier Transform to RESP.mat data.

clear;
close all;
clc;

data = load("RESP.mat"); 

f = 100; % the sampling frequency is set to be 100Hz according to prof.

airflow = data.airflow(:).';
thorax = data.thorax(:).'; % extract two data and 
% convert them to row vectors for future analysis.

N = length(airflow); % here we only calculate length for airflow 
% since two data are recorded simultaneously.

t = (0:N-1)/f; % set the time axis.

% we first extract the mean
meanAirflow = mean(airflow);
meanThorax = mean(thorax);

% apply Fourier Transform
Y_1 = fft(airflow - meanAirflow);
Y_2 = fft(thorax - meanThorax);

% positive frequency index
index = 1 : N/2+1;

F_1 = abs(fftshift(Y_1));
F_2 = abs(fftshift(Y_2));

% apply Fourier Transform
Y_1 = fftshift(fft(airflow - meanAirflow));
Y_2 = fftshift(fft(thorax - meanThorax));

% matching frequency axis for fftshift
if mod(N, 2) == 0
    freq = (-N/2:N/2-1) * f / N;
else
    freq = (-(N-1)/2:(N-1)/2) * f / N;
end

F_1 = abs(Y_1);
F_2 = abs(Y_2);


%% Calculate dominant frequencies

% Only consider positive frequencies due to symmetry.
idx = find(freq > 0);

% Airflow
[peakAirflow, i1] = max(F_1(idx));
domAirflow = freq(idx(i1));

% Thorax
[peakThorax, i2] = max(F_2(idx));
domThorax = freq(idx(i2));

fprintf('Airflow dominant frequency: %.6f Hz\n', domAirflow);
fprintf('Thorax dominant frequency: %.6f Hz\n', domThorax);

fprintf('Airflow rate: %.2f cycles/min\n', 60*domAirflow);
fprintf('Thorax rate: %.2f cycles/min\n', 60*domThorax);


%% Plot the FFT result
figure;

subplot(2,1,1);
plot(freq, F_1);
title('Fourier Spectrum of Airflow');
xlabel('Frequency (Hz)');
ylabel('FFT Magnitude');
xlim([-2,2]);

subplot(2,1,2);
plot(freq, F_2);
title('Fourier Spectrum of Thorax');
xlabel('Frequency (Hz)');
ylabel('FFT Magnitude');
xlim([-2,2]);


