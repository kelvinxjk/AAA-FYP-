%% aaa_theoretical_study.m
% Theoretical study of the AAA mathematical model
% ------------------------------------------------------------
% This script studies:
% 1) Original open-loop model
% 2) Closed-loop controlled model
% using Jacobian-based linearization around an operating point.
%
% ------------------------------------------------------------

clear; clc; close all;

%% ============================================================
% 1) PARAMETERS
% ============================================================

mmHg = 133.322;

% -------------------------
% Original open-loop model
% -------------------------
Pd   = 85 * mmHg;         % downstream pressure [Pa]
Ra   = 2.2e8;             % inlet resistance [Pa*s/m^3]
La   = 7.0e6;             % inlet inertance  [Pa*s^2/m^3]
CAAA = 3.2e-9;            % aneurysm compliance [m^3/Pa]
Rout = 3.0e8;             % outlet resistance [Pa*s/m^3]

% -------------------------
% Closed-loop model
% -------------------------
Kp   = 1.0e-4;
Ki   = 2.0e-4;
Kd   = 0;                 % kept here for documentation
Cd   = 0.62;
rho  = 1060;
Amax = 2.0e-5;
tau_v = 0.05;

% -------------------------
% Reference / operating values
% -------------------------
Pref_eq = 110 * mmHg;     % chosen operating reference [Pa]

% Step amplitudes for theoretical plots
DeltaPref = 10 * mmHg;    % reference step amplitude
DeltaPin  = 10 * mmHg;    % disturbance step amplitude

% Simulation time vector for LTI plots
t = linspace(0, 20, 2000);

%% ============================================================
% 2) MEAN INPUT PRESSURE FROM THE HEART-LIKE WAVEFORM
% ============================================================

% We estimate the operating inlet pressure as the mean of the waveform.
HR = 78;               % bpm
T  = 60 / HR;          % period [s]

tt = linspace(0, T, 5000);
Pin_cycle = arrayfun(@pin_arterial_local, tt);
Pin_eq = mean(Pin_cycle);

fprintf('Estimated mean Pin operating value = %.2f Pa (%.2f mmHg)\n', ...
    Pin_eq, Pin_eq/mmHg);

%% ============================================================
% 3) ORIGINAL OPEN-LOOP MODEL
%    States: x = [Qa ; PAAA]
%    Input : u = Pin
% ============================================================

% Original nonlinear equations:
% La*dQa/dt   = Pin - PAAA - Ra*Qa
% Qout        = (PAAA - Pd)/Rout
% CAAA*dPAAA/dt = Qa - Qout

% --- Open-loop equilibrium point ---
% Steady state:
%   Qa_eq = (PAAA_eq - Pd)/Rout
%   0 = Pin_eq - PAAA_eq - Ra*Qa_eq
%
% Solve analytically:
PAAA_eq_ol = (Pin_eq + (Ra/Rout)*Pd) / (1 + Ra/Rout);
Qa_eq_ol   = (PAAA_eq_ol - Pd) / Rout;
Qout_eq_ol = Qa_eq_ol;

fprintf('\nOPEN-LOOP equilibrium:\n');
fprintf('PAAA_eq_ol = %.2f Pa (%.2f mmHg)\n', PAAA_eq_ol, PAAA_eq_ol/mmHg);
fprintf('Qa_eq_ol   = %.6e m^3/s\n', Qa_eq_ol);
fprintf('Qout_eq_ol = %.6e m^3/s\n', Qout_eq_ol);

% --- Symbolic Jacobian for open-loop ---
syms Qa PAAA Pin real

Qout_ol = (PAAA - Pd)/Rout;

f_ol = [ (Pin - PAAA - Ra*Qa)/La;
         (Qa - Qout_ol)/CAAA ];

x_ol = [Qa; PAAA];
u_ol = Pin;

y_ol = [PAAA;
        Qa;
        Qout_ol];

A_ol_sym = jacobian(f_ol, x_ol);
B_ol_sym = jacobian(f_ol, u_ol);
C_ol_sym = jacobian(y_ol, x_ol);
D_ol_sym = jacobian(y_ol, u_ol);

subs_ol = [Qa, PAAA, Pin];
vals_ol = [Qa_eq_ol, PAAA_eq_ol, Pin_eq];

A_ol = double(subs(A_ol_sym, subs_ol, vals_ol));
B_ol = double(subs(B_ol_sym, subs_ol, vals_ol));
C_ol = double(subs(C_ol_sym, subs_ol, vals_ol));
D_ol = double(subs(D_ol_sym, subs_ol, vals_ol));

sys_ol = ss(A_ol, B_ol, C_ol, D_ol, ...
    'StateName', {'Qa','PAAA'}, ...
    'InputName', {'Pin'}, ...
    'OutputName', {'PAAA','Qa','Qout'});

G_ol_Pin_to_PAAA = minreal(tf(sys_ol('PAAA','Pin')));

fprintf('\nOpen-loop transfer function Pin -> PAAA:\n');
disp(G_ol_Pin_to_PAAA);

%% ============================================================
% 4) CLOSED-LOOP PHYSICAL PLANT (WITHOUT CONTROLLER)
%    States: x = [Qa ; PAAA]
%    Inputs: u = [Pin ; x_valve]
% ============================================================

% Nonlinear outlet valve:
% Qout = Cd*Amax*x*sqrt(2*(PAAA-Pd)/rho)
%
% IMPORTANT:
% We linearize around an operating point where PAAA > Pd,
% so the square-root expression is valid and real.

PAAA_eq_cl = Pref_eq;   % at equilibrium we want output pressure = reference
Qa_eq_cl   = (Pin_eq - PAAA_eq_cl) / Ra;
dP_eq      = PAAA_eq_cl - Pd;

if dP_eq <= 0
    error('Operating point invalid: PAAA_eq_cl must be > Pd for valve flow linearization.');
end

Qout_eq_cl = Qa_eq_cl;
x_eq = Qout_eq_cl / (Cd * Amax * sqrt(2*dP_eq/rho));

if x_eq <= 0 || x_eq >= 1
    warning('Valve operating point x_eq = %.4f is outside the usual (0,1) range.', x_eq);
end

fprintf('\nCLOSED-LOOP PLANT equilibrium:\n');
fprintf('PAAA_eq_cl = %.2f Pa (%.2f mmHg)\n', PAAA_eq_cl, PAAA_eq_cl/mmHg);
fprintf('Qa_eq_cl   = %.6e m^3/s\n', Qa_eq_cl);
fprintf('Qout_eq_cl = %.6e m^3/s\n', Qout_eq_cl);
fprintf('x_eq       = %.6f\n', x_eq);

syms Qa2 PAAA2 Pin2 xval real

Qout_valve = Cd*Amax*xval*sqrt(2*(PAAA2 - Pd)/rho);

f_plant = [ (Pin2 - PAAA2 - Ra*Qa2)/La;
            (Qa2 - Qout_valve)/CAAA ];

x_plant = [Qa2; PAAA2];
u_plant = [Pin2; xval];

y_plant = [PAAA2;
           Qa2;
           Qout_valve];

A_p_sym = jacobian(f_plant, x_plant);
B_p_sym = jacobian(f_plant, u_plant);
C_p_sym = jacobian(y_plant, x_plant);
D_p_sym = jacobian(y_plant, u_plant);

subs_p = [Qa2, PAAA2, Pin2, xval];
vals_p = [Qa_eq_cl, PAAA_eq_cl, Pin_eq, x_eq];

A_p = double(subs(A_p_sym, subs_p, vals_p));
B_p = double(subs(B_p_sym, subs_p, vals_p));
C_p = double(subs(C_p_sym, subs_p, vals_p));
D_p = double(subs(D_p_sym, subs_p, vals_p));

sys_plant = ss(A_p, B_p, C_p, D_p, ...
    'StateName', {'Qa','PAAA'}, ...
    'InputName', {'Pin','x'}, ...
    'OutputName', {'PAAA','Qa','Qout'});

Gx = minreal(tf(sys_plant('PAAA','x')));      % valve opening -> PAAA
Gd = minreal(tf(sys_plant('PAAA','Pin')));    % Pin disturbance -> PAAA

fprintf('\nPlant transfer function x -> PAAA:\n');
disp(Gx);

fprintf('\nPlant transfer function Pin -> PAAA:\n');
disp(Gd);

%% ============================================================
% 5) CONTROLLER + ACTUATOR + LOOP TRANSFER
% ============================================================

% Current controller implementation:
% e  = PAAA - Pref
% u  = Kp*e + Ki*integral(e)
% tau_v * dx/dt = u - x
%
% Since increasing x reduces PAAA, the plant Gx has negative static gain.
% For standard loop-margin analysis, define:
%   L(s) = - C(s) * V(s) * Gx(s)
%
% so that L behaves like the usual positive loop gain used in margin().

Cpi = tf([Kp Ki], [1 0]);     % PI controller
Vact = tf(1, [tau_v 1]);      % actuator

L = minreal(-Cpi * Vact * Gx);

fprintf('\nLoop transfer function L(s) = -C(s)V(s)Gx(s):\n');
disp(L);

% Closed-loop reference tracking transfer
% From the implemented sign convention e = y - r:
% x = V*C*(y-r)
% y = Gx*x + Gd*Pin
%
% Equivalent reference-to-output closed-loop transfer is:
% T_r = feedback(L, 1)
%
% Disturbance transfer from Pin to PAAA:
% T_d = Gd / (1 + L)

T_ref_to_PAAA = minreal(feedback(L, 1));
T_Pin_to_PAAA = minreal(Gd / (1 + L));

%% ============================================================
% 6) FULL CLOSED-LOOP AUGMENTED MODEL VIA JACOBIAN
%    States: [Qa ; PAAA ; x ; xi]
%    Inputs: [Pref ; Pin]
% ============================================================

% Nonlinear closed-loop equations:
%
% dQa/dt   = (Pin - PAAA - Ra*Qa)/La
% Qout     = Cd*Amax*x*sqrt(2*(PAAA-Pd)/rho)
% dPAAA/dt = (Qa - Qout)/CAAA
% e        = PAAA - Pref
% u        = Kp*e + Ki*xi
% dx/dt    = (u - x)/tau_v
% dxi/dt   = e

xi_eq = x_eq / Ki;   % because at equilibrium e = 0 and u = x = Ki*xi

syms Qa3 PAAA3 x3 xi3 Pref3 Pin3 real

Qout_cl = Cd*Amax*x3*sqrt(2*(PAAA3 - Pd)/rho);
e_cl    = PAAA3 - Pref3;
u_pid   = Kp*e_cl + Ki*xi3;

f_cl = [ (Pin3 - PAAA3 - Ra*Qa3)/La;
         (Qa3 - Qout_cl)/CAAA;
         (u_pid - x3)/tau_v;
         e_cl ];

x_cl = [Qa3; PAAA3; x3; xi3];
u_cl = [Pref3; Pin3];

y_cl = [PAAA3;
        Qa3;
        Qout_cl;
        x3];

A_cl_sym = jacobian(f_cl, x_cl);
B_cl_sym = jacobian(f_cl, u_cl);
C_cl_sym = jacobian(y_cl, x_cl);
D_cl_sym = jacobian(y_cl, u_cl);

subs_cl = [Qa3, PAAA3, x3, xi3, Pref3, Pin3];
vals_cl = [Qa_eq_cl, PAAA_eq_cl, x_eq, xi_eq, Pref_eq, Pin_eq];

A_cl = double(subs(A_cl_sym, subs_cl, vals_cl));
B_cl = double(subs(B_cl_sym, subs_cl, vals_cl));
C_cl = double(subs(C_cl_sym, subs_cl, vals_cl));
D_cl = double(subs(D_cl_sym, subs_cl, vals_cl));

sys_cl = ss(A_cl, B_cl, C_cl, D_cl, ...
    'StateName', {'Qa','PAAA','x','xi'}, ...
    'InputName', {'Pref','Pin'}, ...
    'OutputName', {'PAAA','Qa','Qout','x'});

Gcl_Pref_to_PAAA = minreal(tf(sys_cl('PAAA','Pref')));
Gcl_Pin_to_PAAA  = minreal(tf(sys_cl('PAAA','Pin')));

fprintf('\nFull closed-loop transfer function Pref -> PAAA:\n');
disp(Gcl_Pref_to_PAAA);

fprintf('\nFull closed-loop transfer function Pin -> PAAA:\n');
disp(Gcl_Pin_to_PAAA);

%% ============================================================
% 7) POLES / DAMPING / STABILITY INFORMATION
% ============================================================

fprintf('\n=== Open-loop poles ===\n');
disp(pole(sys_ol));

fprintf('\n=== Plant poles (valve-based plant) ===\n');
disp(pole(sys_plant));

fprintf('\n=== Closed-loop augmented poles ===\n');
disp(pole(sys_cl));

fprintf('\n=== Closed-loop damping info ===\n');
damp(sys_cl)

[GM, PM, Wcg, Wcp] = margin(L);
fprintf('\n=== Stability margins of L(s) ===\n');
fprintf('Gain Margin  = %.4f (abs), %.2f dB\n', GM, 20*log10(GM));
fprintf('Phase Margin = %.2f deg\n', PM);
fprintf('Wcg          = %.4f rad/s\n', Wcg);
fprintf('Wcp          = %.4f rad/s\n', Wcp);

%% ============================================================
% 8) STEP RESPONSES
% ============================================================

% Open-loop step: Pin -> PAAA
figure('Name','Open-loop step response: Pin -> PAAA','Color','w');
step(DeltaPin * G_ol_Pin_to_PAAA, t);
grid on;
title('Open-loop Step Response: \DeltaPin \rightarrow PAAA');
ylabel('PAAA change [Pa]');

% Closed-loop reference step: Pref -> PAAA
figure('Name','Closed-loop step response: Pref -> PAAA','Color','w');
step(DeltaPref * Gcl_Pref_to_PAAA, t);
grid on;
title('Closed-loop Step Response: \DeltaPref \rightarrow PAAA');
ylabel('PAAA change [Pa]');

% Closed-loop disturbance step: Pin -> PAAA
figure('Name','Closed-loop disturbance response: Pin -> PAAA','Color','w');
step(DeltaPin * Gcl_Pin_to_PAAA, t);
grid on;
title('Closed-loop Disturbance Response: \DeltaPin \rightarrow PAAA');
ylabel('PAAA change [Pa]');

% Step info for reference tracking
info_ref = stepinfo(DeltaPref * Gcl_Pref_to_PAAA);
fprintf('\n=== Step info: closed-loop Pref -> PAAA ===\n');
disp(info_ref);

%% ============================================================
% 9) BODE / NYQUIST / MARGINS / ROOT LOCUS
% ============================================================

figure('Name','Bode plot of loop transfer L(s)','Color','w');
margin(L); grid on;
title('Bode Plot with Stability Margins: L(s) = -C(s)V(s)G_x(s)');

figure('Name','Nyquist plot of loop transfer L(s)','Color','w');
nyquist(L); grid on;
title('Nyquist Plot of Loop Transfer L(s)');

figure('Name','Pole-zero map: closed-loop augmented system','Color','w');
pzmap(sys_cl); grid on;
title('Pole-Zero Map of Closed-Loop Augmented System');

figure('Name','Root locus of loop transfer L(s)','Color','w');
rlocus(L); grid on;
title('Root Locus of L(s)');

%% ============================================================
% 10) TIME-DOMAIN COMPARISON: LINEAR CLOSED-LOOP MODEL
% ============================================================

% Compare response to a +10 mmHg reference step and a +10 mmHg Pin step
u_ref = DeltaPref * ones(size(t));
u_pin = zeros(size(t));

[y_ref, t_ref] = lsim(sys_cl('PAAA','Pref'), u_ref, t);
[y_pin, t_pin] = lsim(sys_cl('PAAA','Pin'), DeltaPin*ones(size(t)), t);

figure('Name','Linearized closed-loop responses','Color','w');
plot(t_ref, y_ref, 'LineWidth', 1.4); hold on;
plot(t_pin, y_pin, '--', 'LineWidth', 1.4);
grid on;
xlabel('Time [s]');
ylabel('\DeltaPAAA [Pa]');
legend('\DeltaPref \rightarrow PAAA', '\DeltaPin \rightarrow PAAA', 'Location', 'best');
title('Linearized Closed-Loop Responses');

%% ============================================================
% 11) PRINT NUMERICAL STATE-SPACE MATRICES
% ============================================================

fprintf('\n=== A_ol ===\n'); disp(A_ol);
fprintf('=== B_ol ===\n'); disp(B_ol);
fprintf('=== C_ol ===\n'); disp(C_ol);
fprintf('=== D_ol ===\n'); disp(D_ol);

fprintf('\n=== A_cl ===\n'); disp(A_cl);
fprintf('=== B_cl ===\n'); disp(B_cl);
fprintf('=== C_cl ===\n'); disp(C_cl);
fprintf('=== D_cl ===\n'); disp(D_cl);

%% ============================================================
% 12) SUMMARY TEXT
% ============================================================

fprintf('\n============================================================\n');
fprintf('SUMMARY\n');
fprintf('------------------------------------------------------------\n');
fprintf('1) sys_ol  : original open-loop linearized model\n');
fprintf('2) sys_plant : valve-based plant linearized around x_eq\n');
fprintf('3) sys_cl  : full closed-loop augmented linearized model\n');
fprintf('4) G_ol_Pin_to_PAAA : original open-loop transfer function\n');
fprintf('5) Gx      : plant transfer from valve opening x to PAAA\n');
fprintf('6) Gd      : plant transfer from Pin disturbance to PAAA\n');
fprintf('7) L       : loop transfer used for Bode/Nyquist/margins\n');
fprintf('8) Gcl_Pref_to_PAAA : closed-loop reference tracking TF\n');
fprintf('9) Gcl_Pin_to_PAAA  : closed-loop disturbance TF\n');
fprintf('============================================================\n');

%% ============================================================
% LOCAL FUNCTION: HEART-LIKE INLET PRESSURE WAVEFORM
% ============================================================

function Pin = pin_arterial_local(t)
    % Same waveform style used in the Simulink work
    % Output in Pa

    HR = 78;
    T  = 60 / HR;

    Pdia = 100;               % mmHg
    PulseAmp = 70;            % mmHg

    t_peak = 0.14;
    tau_decay = 0.23;

    shoulderAmp = 14;         % mmHg
    shoulderCenter = 0.23;
    shoulderWidth  = 0.040;

    notchDepth = 10;          % mmHg
    notchCenter = 0.29;
    notchWidth  = 0.015;

    mmHg_to_Pa = 133.322;

    tau = mod(t, T);

    if tau <= t_peak
        p_mmHg = Pdia + PulseAmp * sin((pi/2) * (tau / t_peak))^2.6;
    else
        p_mmHg = Pdia + PulseAmp * exp(-(tau - t_peak) / tau_decay);
    end

    p_mmHg = p_mmHg ...
           + shoulderAmp * exp(-((tau - shoulderCenter) / shoulderWidth)^2) ...
           - notchDepth  * exp(-((tau - notchCenter)   / notchWidth)^2);

    Pin = p_mmHg * mmHg_to_Pa;
end