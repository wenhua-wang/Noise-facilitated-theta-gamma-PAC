clear all; clc
T =30* 60 * 1000; 
dt = 1e-1;
time_array = 0:dt:T;



A = 0.02;                    
stim_freq = 4;               % Hz

phi0 =pi/2;                 

target_phase =0;            
                        

stim_window = 60;           
conduction_delay = 30;      

refractory_period = 150;     
window_size = 50;           


D3 = 0.8;
m3 = 0.04;

for k=1:10
stim_noise = gauss_colored(dt, time_array, D3, m3);



[V_ca1e, Ve, P_CA3, PP, trough_times, stim_periods, period_est_trace, stim_gate,stim_start_times,stim_end_times, I_DBS] = ...
    HIPPcliji( ...
        dt, time_array, window_size, ...
        stim_noise, A, stim_freq, phi0, ...
        target_phase, stim_window, conduction_delay, refractory_period);

 %HIPPcl_predictive_phase_locked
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

I1{k}=I_DBS;

end
