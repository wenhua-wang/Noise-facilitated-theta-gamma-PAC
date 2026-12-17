clear all; clc

T =30*60*1000; 
dt = 1e-1;
time_array = 0:dt:T;

%stimulus_duration = 1000;
time_noise = 10*1000:dt:T; 

m3=0.05;


A=0.02;

stimulus_amplitude_sin=A*sin(2*pi*4.*time_noise/1000);

%num_signals = 30*60;
%noise= zeros(num_signals, length(time_noise));

D3=0.1;

MM=zeros(1,10);

for k=1:1

noise= gauss_colored(dt, time_noise, D3, m3);

[V_ca1e,Ve,V_s] =HIPP(dt, time_array,noise,stimulus_amplitude_sin);



lfp=Ve(10*10000:end);

%clearvars -except lfp D3 k

%srate=10000;
srate=10000;
data_length=length(lfp);

PhaseFreqVector=3:0.5:8;
AmpFreqVector=20:5:100;

PhaseFreq_BandWidth=1;
AmpFreq_BandWidth=10;%20;


%% Define phase bins

nbin = 18; % number of phase bins
position=zeros(1,nbin); % this variable will get the beginning (not the center) of each phase bin (in rads)
winsize = 2*pi/nbin;
for j=1:nbin 
    position(j) = -pi+(j-1)*winsize; 
end

%% Filtering and Hilbert transform
[AmpFreqTransformed,PhaseFreqTransformed] =FILT(lfp,srate,AmpFreqVector, ...
    PhaseFreqVector, data_length,AmpFreq_BandWidth,PhaseFreq_BandWidth);

%% Compute MI and comodulogram
Comodulogram =MIMA(AmpFreqVector,PhaseFreqVector, AmpFreqTransformed, ...
    PhaseFreqTransformed,AmpFreq_BandWidth,PhaseFreq_BandWidth,position);

%plot comodulogram
%clf

% savePlotToFolder(D3)
% close(gcf);

%MM=Comodulogram(4:8,3:10);
%M = max(MM,[],"all");
%M_c{k}=Comodulogram;
%end
lfp=Ve(10*10000:end);

%clearvars -except lfp D3 k

Pf1 = 4;
Pf2 = 8;
Af1 = 30;
Af2 = 100;

nbin = 18; % number of phase bins
position=zeros(1,nbin); % this variable will get the beginning (not the center) of each phase bin (in rads)
winsize = 2*pi/nbin;
for j=1:nbin 
    position(j) = -pi+(j-1)*winsize; 
end


%srate=10000;
srate=10000;

[MI,MeanAmp] = ModIndex_v1(lfp,srate,Pf1,Pf2,Af1,Af2,position);

MM(k)=MI;

end



%disp(MI)
% %end
figure
contourf(PhaseFreqVector+PhaseFreq_BandWidth/2,AmpFreqVector+AmpFreq_BandWidth/2,Comodulogram',30,'lines','none')
set(gca,'fontsize',14)
ylabel('Amplitude Frequency (Hz)')
xlabel('Phase Frequency (Hz)')
cmap = jet(256);
colormap(cmap);
%clim([0 0.06])
colorbar
xlim([4 8])
ylim([30 100])
%title(['MI = ' num2str(MI)])
% 
% 
% figure
% bar(10:20:720,[MeanAmp,MeanAmp]/sum(MeanAmp),'k')
% xlim([0 720])
% set(gca,'xtick',0:360:720)
% xlabel('Phase (Deg)')
% ylabel('Amplitude (mV)')