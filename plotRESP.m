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
                  
figure;

% plot airflow signal
subplot(2, 1, 1);
plot(t, airflow)
title('Airflow Signal');
xlabel('Time');
ylabel('Amplitude');

% plot thorax signal
subplot(2, 1, 2);
plot(t,thorax);
title('Thorax Signal');
xlabel('Time');
ylabel('Amplitude');

