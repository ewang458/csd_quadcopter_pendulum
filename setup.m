%% SETUP TO RUN BEFORE RUNNING DRONE.SLX

load('parameters.mat');
%% physical params defined by the project
m = 1.587; %kg
m_p = 0.25; %kg
g = 9.8065; %m/s^2
A = 0.0625; %m^2
rho = 1.225; %kg/m^3
R_rotor = 0.127; %m
A_r = pi * R_rotor^2; %m^2
L = 0.243; %m
l = 0.5; %m
k = 3.17 * 10^-5; %Ns^2
b = 7.69 * 10^-7; %Nms^2
I_xx = 0.0213; %kgm^2
I_yy = 0.0213; %kgm^2
I_zz = 0.0282; %kgm^2
k_D = 0.25; %kg/s
M = m+m_p;

%% waypoints
wps0 = [2  3  6  7   9  3  4  5;
        5  1  10  9   6  5  8  7;
        8  5  3  10  5  4  10  3];

%% p params
p.L   = 0.243;
p.ell = 0.5;
p.waypointx = wps0(1,:);
p.waypointy = wps0(2,:);
p.waypointz = wps0(3,:);

%% actuator 
u2omega = (1/(4*b*L*k)) * [b*L, 2*b, 0, L*k; b*L, 0, 2*b, -L*k; b*L, -2*b, 0, L*k; b*L, 0, -2*b, -L*k];
omega2u = [k, k, k, k; L*k, 0, -L*k, 0; 0, L*k, 0, -L*k; b, -b, b, -b];

%% A linearized state matrix (phase 1)
Avv = diag([-k_D/m, -k_D/m, -k_D/M]);
Av_eta = [ 0, (M*g) / m,  0;
    -(M*g)/m,   0,   0;
    0,      0,   0];
Av_alpha = [-(m_p * g)/m;
    0;
    0];
a_alpha_v   = [k_D / (M * l), 0, 0];
a_alpha_eta = [0, -g/l, 0];

A_sys = zeros(14, 14);
A_sys(1:3, 4:6) = eye(3);
A_sys(4:6, 4:6)   = Avv;
A_sys(4:6, 7:9)   = Av_eta;
A_sys(4:6, 13)    = Av_alpha;
A_sys(7:9, 10:12) = eye(3);
A_sys(13, 14) = 1;
A_sys(14, 4:6) = a_alpha_v;
A_sys(14, 7:9) = a_alpha_eta;
A_sys(14, 13)  = g / l;

%% B matrix
B_v = [0,   0, 0, 0;
       0,   0, 0, 0;
       1/M, 0, 0, 0];

B_nu = [0, 1/I_xx, 0,      0;
        0, 0,      1/I_yy, 0;
        0, 0,      0,      1/I_zz];

B_sys = zeros(14, 4);
B_sys(4:6, :)   = B_v;
B_sys(10:12, :) = B_nu;

%% C & D matrix
measured_indices = [1, 2, 3, 7, 8, 9]; % 6 measured states

C_sys = zeros(6, 14);
for idx = 1:6
    C_sys(idx, measured_indices(idx)) = 1;
end
D_sys = zeros(6, 4);

%% LQR for linearized controller design, kalman for observer

Q = diag([44.44  44.44  47.79  3.607  3.607  50.28  7.335  7.335  26.3  0.08601  0.172  0.5304  60.61  6678]);
R = diag([1.99  563  5.567  1310]);

K = lqr(A_sys, B_sys, Q, R);

G = eye(14);
B_aug = [B_sys, G];
D_aug = [D_sys, zeros(6, 14)];

Q_obs = diag([16.63  16.63  16.63  166.3  16.63  16.63  16.63  16.63  16.63  16.63  166.3  16.63  498.9  665.2]);
R_obs = 0.01 * eye(6);

sys_augmented = ss(A_sys, B_aug, C_sys, D_aug);
[kalmf_linear, L_obs, P_linear] = kalman(sys_augmented, Q_obs, R_obs, [], 1:6, 1:4);

%% discretized controller and observer
Ts = 0.01;

sys_c = ss(A_sys, B_sys, C_sys, D_sys);
sys_d = c2d(sys_c, Ts, 'zoh');

A_d = sys_d.A;
B_d = sys_d.B;
C_d = sys_d.C;
D_d = sys_d.D;

K_discrete = dlqr(A_d,B_d,Q*Ts,R*Ts);

G_d = eye(14);
B_aug_d = [B_d, G_d];
D_aug_d = [D_d, zeros(6, 14)];
sys_augmented_discrete = ss(A_d, B_aug_d, C_d, D_aug_d, Ts);

Q_obs_d = Q_obs * Ts;
R_obs_d = R_obs / Ts;

[kalmf_discrete, L_discrete, P_discrete, M_discrete] = kalman(sys_augmented_discrete, Q_obs_d, R_obs_d, [], 1:6, 1:4);