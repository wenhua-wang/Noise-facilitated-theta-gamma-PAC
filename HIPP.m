function [V_ca1e,Ve,V_s] =HIPP(dt, time_array, noise,stimulus_amplitude_sin)

vec_len = length(time_array);

w_ca1EI=5; w_ca1IE=16; w_IS=8; w_SP=30;

D=0.1;
noise4=gauss(dt,time_array,D);

P_CA3=2.2*ones(1,vec_len)+noise4;

P_S=4;
be=1.3; bi=2;
theta_e=4; theta_i=3.7;  
taoca1e=30;taoca1p=30;taoca1i=30;taos=30;

w_EE=2.4;w_EI=2;w_IE=2;
taoe=3.2;taoi=3.2;
beta=4;
theta_I=0;
theta_E=0*sin(2*pi*4.*time_array/1000);
taod=200; taof=1500;
U0=0.2;

syms xe
fe=1/(1+exp(-be*(xe- theta_e)))-1/(1+exp(be*theta_e));
ke=limit(fe, xe, inf);   
ke=double(ke);

syms xi
fi=1/(1+exp(-bi*(xi- theta_i)))-1/(1+exp(bi*theta_i));
ki=limit(fi, xi, inf); % 
ki=double(ki);


w=2.5;%2.5;%3; 
w1=0.5;%0.5;
w_ca1EE=10;


%fs = 1000/dt;
%[b, a] = butter(filter_order, cutoff_freq/(fs/2), 'low');
%noise= gauss_colored(dt,time_noise,D3,m3);


Ve=zeros(1,vec_len);
Vi=zeros(1,vec_len);
V_ca1e=zeros(1,vec_len);
V_ca1p=zeros(1,vec_len);
V_ca1i=zeros(1,vec_len);
V_s=zeros(1,vec_len);
xl=zeros(1,vec_len);
ul=zeros(1,vec_len);


for t = 2:vec_len

    if t>10*10000
      P_CA3(t) = P_CA3(t)+noise(t-10*10000)+stimulus_amplitude_sin(t-10*10000);%-10*10000);
    end

    xe=theta_E(t-1)+w_EE*Ve(t-1)+w*V_ca1e(t-1)-w_IE*Vi(t-1);
    xi=theta_I+w_EI*Ve(t-1);
    
    Qe=1/(1+exp(-beta*(xe-1)));
    Qi=1/(1+exp(-beta*(xi-1)));
    
    Ve(t)=Ve(t-1)+dt*((-Ve(t-1)+Qe)./taoe);
    Vi(t)=Vi(t-1)+dt*((-Vi(t-1)+Qi)./taoi);
    
    x_ca1e=-w_ca1EI*V_ca1i(t-1)+P_CA3(t-1)+w1*Ve(t-1)+w_ca1EE*xl(t-1)*ul(t-1)*V_ca1e(t-1);
    x_ca1p=w_ca1IE*V_ca1e(t-1);
    x_ca1i=-w_IS*V_s(t-1)+P_CA3(t-1)+w1*Ve(t-1);
    x_s   =-w_SP*V_ca1p(t-1)+P_S;

    Qca1e=1/(1+exp(-be*(x_ca1e- theta_e)))-1/(1+exp(be*theta_e));
    Qca1p=1/(1+exp(-bi*(x_ca1p- theta_i)))-1/(1+exp(bi*theta_i));
    Qca1i=1/(1+exp(-bi*(x_ca1i- theta_i)))-1/(1+exp(bi*theta_i));
    Qs   =1/(1+exp(-bi*(x_s- theta_i)))-1/(1+exp(bi*theta_i));

    Qee=1/(1+exp(-be*(V_ca1e(t-1)- theta_e)))-1/(1+exp(be*theta_e));

    xl(t)=xl(t-1)+dt*(((1-xl(t-1))/taod)-ul(t-1)*xl(t-1)* Qee);
    ul(t)=ul(t-1)+dt*(((U0-ul(t-1))/taof)+U0*(1-ul(t-1))* Qee);

    V_ca1e(t)=V_ca1e(t-1)+dt*((-V_ca1e(t-1)+(ke-V_ca1e(t-1))*Qca1e)./taoca1e);
    V_ca1p(t)=V_ca1p(t-1)+dt*((-V_ca1p(t-1)+(ki-V_ca1p(t-1))*Qca1p)./taoca1p);
    V_ca1i(t)=V_ca1i(t-1)+dt*((-V_ca1i(t-1)+(ki-V_ca1i(t-1))*Qca1i)./taoca1i);
    V_s(t)=V_s(t-1)+dt*((-V_s(t-1)+(ki-V_s(t-1))*Qs)./taos);

  
end 

end







