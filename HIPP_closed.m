function [V_ca1e, Ve, P_CA3, PP, trough_times, stim_periods, period_est_trace, stim_gate, stim_start_times, stim_end_times, I_DBS] = ...
    HIPPcliji( ...
        dt, time_array, window_size, ...
        stim_noise, A, stim_freq, phi0, ...
        target_phase, stim_window, conduction_delay, refractory_period)



vec_len = length(time_array);



w_ca1EI = 5;
w_ca1IE = 16;
w_IS    = 8;
w_SP    = 30;

D = 0.1;
noise4 = gauss(dt, time_array, D);

P_CA3 = 2.2 * ones(1, vec_len) + noise4;
PP = P_CA3;

P_S = 4;

be = 1.3;
bi = 2;

theta_e = 4;
theta_i = 3.7;

taoca1e = 30;
taoca1p = 30;
taoca1i = 30;
taos    = 30;

w_EE = 2.4;
w_EI = 2;
w_IE = 2;

taoe = 3.2;
taoi = 3.2;

beta = 4;

theta_I = 0;
theta_E = 0 * sin(2 * pi * 4 .* time_array / 1000);

taod = 200;
taof = 1500;
U0   = 0.2;

ke = 1 - 1 / (1 + exp(be * theta_e));
ki = 1 - 1 / (1 + exp(bi * theta_i));

w  = 2.5;
w1 = 0.5;
w_ca1EE = 10;



window_points = round(window_size / dt);
if window_points < 20
    error('window_size too small');
end

threshold_ratio = 0.5;   

detect_start_time = 10000; % ms
trough_times = [];


smooth_win_ms  = 10;                             
smooth_win_pts = max(3, round(smooth_win_ms / dt));


trough_halfwin_ms  = 20;                        
trough_halfwin_pts = max(2, round(trough_halfwin_ms / dt));


min_trough_distance_ms  = refractory_period;    
min_trough_distance_pts = max(1, round(min_trough_distance_ms / dt));


signal_buffer = zeros(1, window_points);         
smooth_buffer = zeros(1, window_points);         
buffer_index = 1;

detect_disabled_until = -inf;
last_detected_trough_idx = -inf;



default_period = 1000 / stim_freq;    
T_est = default_period;

T_min = 0.5 * default_period;
T_max = 1.5 * default_period;

period_est_trace = nan(1, vec_len);

period_alpha = 0.3;

last_trough_time = nan;
prev_trough_time = nan;



stim_gate = zeros(1, vec_len);
stim_periods = [];

stim_active = false;
stim_start_time = inf;
stim_end_time = inf;

stim_scheduled = false;
scheduled_start_time = inf;
scheduled_end_time = inf;

last_scheduled_trough_time = -inf;
I_DBS = zeros(1, vec_len);



Ve      = zeros(1, vec_len);
Vi      = zeros(1, vec_len);

V_ca1e  = zeros(1, vec_len);
V_ca1p  = zeros(1, vec_len);
V_ca1i  = zeros(1, vec_len);
V_s     = zeros(1, vec_len);

xl      = zeros(1, vec_len);
ul      = zeros(1, vec_len);

xl(1) = 1;
ul(1) = U0;

stim_start_times = [];
stim_end_times   = [];

detect_signal = zeros(1, vec_len); % Causal smoothed V_ca1e for all detection criteria



for t = 4:vec_len

    current_time = time_array(t);



    if stim_scheduled && current_time >= scheduled_start_time
        stim_scheduled = false;

        stim_active = true;
        stim_start_time = scheduled_start_time;
        stim_end_time = scheduled_end_time;

        stim_periods(end+1, :) = [stim_start_time, stim_end_time];
        stim_start_times(end+1) = current_time;
    end



    if stim_active && current_time >= stim_end_time
        stim_active = false;
        stim_start_time = inf;
        stim_end_time = inf;
        stim_end_times(end+1) = current_time;
    end



    if stim_active

        stim_local_time = current_time - stim_start_time;

        if stim_local_time >= 0 && stim_local_time <= stim_window

            stim_value = A * sin(2 * pi * stim_freq * stim_local_time / 1000 + phi0) ...
                         + stim_noise(t-1);

            P_CA3(t-1) = P_CA3(t-1) + stim_value;
            stim_gate(t-1) = 1;
            I_DBS(t-1) = stim_value;

        end
    end



    xe = theta_E(t-1) ...
        + w_EE * Ve(t-1) ...
        + w * V_ca1e(t-1) ...
        - w_IE * Vi(t-1);

    xi = theta_I ...
        + w_EI * Ve(t-1);

    Qe = 1 / (1 + exp(-beta * (xe - 1)));
    Qi = 1 / (1 + exp(-beta * (xi - 1)));

    Ve(t) = Ve(t-1) + dt * ((-Ve(t-1) + Qe) / taoe);
    Vi(t) = Vi(t-1) + dt * ((-Vi(t-1) + Qi) / taoi);



    x_ca1e = -w_ca1EI * V_ca1i(t-1) ...
             + P_CA3(t-1) ...
             + w1 * Ve(t-1) ...
             + w_ca1EE * xl(t-1) * ul(t-1) * V_ca1e(t-1);

    x_ca1p = w_ca1IE * V_ca1e(t-1);

    x_ca1i = -w_IS * V_s(t-1) ...
             + P_CA3(t-1) ...
             + w1 * Ve(t-1);

    x_s = -w_SP * V_ca1p(t-1) + P_S;

    Qca1e = 1 / (1 + exp(-be * (x_ca1e - theta_e))) ...
            - 1 / (1 + exp(be * theta_e));

    Qca1p = 1 / (1 + exp(-bi * (x_ca1p - theta_i))) ...
            - 1 / (1 + exp(bi * theta_i));

    Qca1i = 1 / (1 + exp(-bi * (x_ca1i - theta_i))) ...
            - 1 / (1 + exp(bi * theta_i));

    Qs = 1 / (1 + exp(-bi * (x_s - theta_i))) ...
         - 1 / (1 + exp(bi * theta_i));

    Qee = 1 / (1 + exp(-be * (V_ca1e(t-1) - theta_e))) ...
          - 1 / (1 + exp(be * theta_e));



    xl(t) = xl(t-1) + dt * ( ...
        ((1 - xl(t-1)) / taod) ...
        - ul(t-1) * xl(t-1) * Qee );

    ul(t) = ul(t-1) + dt * ( ...
        ((U0 - ul(t-1)) / taof) ...
        + U0 * (1 - ul(t-1)) * Qee );



    V_ca1e(t) = V_ca1e(t-1) + dt * ...
        ((-V_ca1e(t-1) + (ke - V_ca1e(t-1)) * Qca1e) / taoca1e);

    V_ca1p(t) = V_ca1p(t-1) + dt * ...
        ((-V_ca1p(t-1) + (ki - V_ca1p(t-1)) * Qca1p) / taoca1p);

    V_ca1i(t) = V_ca1i(t-1) + dt * ...
        ((-V_ca1i(t-1) + (ki - V_ca1i(t-1)) * Qca1i) / taoca1i);

    V_s(t) = V_s(t-1) + dt * ...
        ((-V_s(t-1) + (ki - V_s(t-1)) * Qs) / taos);





    left_smooth_idx = max(1, t - smooth_win_pts + 1);
    detect_signal(t) = mean(V_ca1e(left_smooth_idx:t));
    signal_buffer(buffer_index) = V_ca1e(t);
    smooth_buffer(buffer_index) = detect_signal(t);
    current_buffer_index = buffer_index;



    can_detect = ...
        t > max(window_points, 2 * trough_halfwin_pts + 2) && ...
        current_time >= detect_start_time && ...
        current_time >= detect_disabled_until;

    if can_detect

        if current_buffer_index < window_points
            smooth_window_data = [smooth_buffer(current_buffer_index+1:end), ...
                                  smooth_buffer(1:current_buffer_index)];
        else
            smooth_window_data = smooth_buffer;
        end

        window_mean = mean(smooth_window_data);
        window_std  = std(smooth_window_data);
        lower_threshold = window_mean - threshold_ratio * window_std;

        
        candidate_idx = t - trough_halfwin_pts;

        left_idx  = candidate_idx - trough_halfwin_pts;
        right_idx = candidate_idx + trough_halfwin_pts;

        if left_idx >= 1 && right_idx <= vec_len

            local_segment = detect_signal(left_idx:right_idx);
            center_pos = trough_halfwin_pts + 1;
            candidate_value_smooth = local_segment(center_pos);
            [~, min_pos] = min(local_segment);
            is_local_trough = (min_pos == center_pos);

          
            is_below_threshold = (candidate_value_smooth < lower_threshold);

           
            far_enough_from_last = ...
                (candidate_idx - last_detected_trough_idx >= min_trough_distance_pts);

            if is_local_trough && is_below_threshold && far_enough_from_last

                trough_time = time_array(candidate_idx);

                last_detected_trough_idx = candidate_idx;

               
                prev_trough_time = last_trough_time;
                last_trough_time = trough_time;

                if ~isnan(prev_trough_time)
                    T_new = last_trough_time - prev_trough_time;

                    if T_new >= T_min && T_new <= T_max
                        T_est = (1 - period_alpha) * T_est + period_alpha * T_new;
                    end
                end

              
                period_est_trace(candidate_idx) = T_est;

                if ~stim_active && ~stim_scheduled
                    stim_scheduled = true;
                    scheduled_start_time = current_time + dt;
                    scheduled_end_time = scheduled_start_time + stim_window;
                    last_scheduled_trough_time = trough_time;
                    detect_disabled_until = current_time + refractory_period;
                    trough_times(end+1) = trough_time;
                end
            end
        end
    end


    buffer_index = mod(buffer_index, window_points) + 1;


end

end