close all;
clear;
clc;

scrsz = get(0, 'ScreenSize');
Plot = 1;

% BK analysis parameters, same as in the example.
pass = 3;
over = 16;
D = 5;
epsilon = 1e-4;
IFmethod = 3;
Carrier = 5;

% load data
data = load("RESP.mat");
airflow = data.airflow(:).';
thorax = data.thorax(:).';

flow = airflow; % change this line to switch from airflow to thorax

N = length(airflow); % here we only calculate length for airflow 
                     % since two data are recorded simultaneously.

f = 100; % sampling frequency is set to be 100 Hz

t = (0 : N-1) / f; 

flow = flow - mean(flow);

y = hilbert(flow);
y = y .* exp(sqrt(-1)*2*pi*5*t) ; % add a carrier wave

% flip to remove the boundary effect
y = [y fliplr(conj(y))]; 

% apply P_+ to get the holomorphic signal
%f = hilbert(y) ;
mask = ones(1, length(y)) ; 
mask(length(y)/2+1:end) = 0 ;
f = ifft(fft(y).*mask) ;


[High, Low, B, G, B_phase, B_phase_der, B_prod] = BKdecomp(f, pass, length(f), over, D, epsilon, IFmethod);


% Factor used to remove the carrier wave
removeCarrier = exp(-1i*2*pi*Carrier*t);

% Initial low-frequency term
L1 = Low(1,:) .* removeCarrier;

% First oscillatory component
C1 = B_prod(1,:) .* Low(2,:) .* removeCarrier;

% Second oscillatory component
C2 = B_prod(2,:) .* Low(3,:) .* removeCarrier;

% Remaining residual
R = B_prod(3,:) .* G(3,:) .* removeCarrier;


figure('Name','BK Decomposition of Airflow', 'Color','w');

subplot(5,1,1);
plot(t,flow,'k','LineWidth',1);
title('Original Airflow with Mean Removed');
ylabel('a.u.');

subplot(5,1,2);
plot(t,real(L1),'k','LineWidth',1);
title('Initial Low-Frequency Term: L1');
ylabel('a.u.');

subplot(5,1,3);
plot(t,real(C1),'k','LineWidth',1);
title('First BK Component: B1 L2');
ylabel('a.u.');

subplot(5,1,4);
plot(t,real(C2),'k','LineWidth',1);
title('Second BK Component: B1 B2 L3');
ylabel('a.u.');

subplot(5,1,5);
plot(t,real(R),'k','LineWidth',1);
title('Residual: B1 B2 B3 G3');
ylabel('a.u.');
xlabel('Time (s)');
