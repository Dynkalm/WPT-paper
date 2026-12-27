%Waveform Optimization using MRT, SCP-GP, SCP-QCLP algorithm
%Used for DNN data

%%%%%Initial Setting%%%%%
f_c = 915*10^6; %Central frequency
N = 16; %Number of frequency tones
B = [910*10^6, 920*10^6]; %Bandwidth
Delta_f = (B(2) - B(1)) / N; %Frequency difference
f_0 = ceil(B(1) / Delta_f) * Delta_f; %Initial frequency
P_T = 10; %Maximum Power Constraint
h = 0.007 * ones(1, N); %Amplitude of the channel frequency response
psi = zeros(1, N); %Phase of the channel frequency response

f = B(1)+Delta_f : Delta_f : B(2); %Multisine Frequency
omega = 2 * pi * f; %Multisine angular frequency
T = 1 / Delta_f; %Period

%Rectenna Circuit
R_s = 50; %Antenna resistance
R_in = R_s; %Perfect Impedance matching
R_L = 1600; %Load resistance
CR_L = 5*T/R_L; %Capacitance of LPF in rectenna -> Normalized voltage fluctuation = 1 - exp(-0.02) = 1.98% (Reasonable)

%Diode Variable
I_0 = 5 * 10^(-2); %Reverse bias saturation current
V_0 = 25.86 * 10^(-1); %Thermal voltage
eta = 1.05; %Ideality factor

%Paper example standardization
h_00 = dlmread('C:/Users/happy/OneDrive/문서/Research/Wave Optimization 2023-/Data/Antenna/h_data_0.txt');
h_0 = zeros(1,16);
for i=1:16
    h_0(i) = h_00(4*i);
end
d_0 = 1; %(meter)

%System modeling (DMPT)
lambda = 299792458 / f_c; %Dividend: speed of light


%%%%% LHS Data Generation %%%%%
Num = 10; % Number of samples
num_vars = 16;
lb = 0.001;
ub = 0.1;

% Generate LHS matrix: 10 samples (rows) by 16 variables (columns)
% Scaling from [0,1] to [0.001, 0.1]
h_samples = lb + (ub - lb) * lhsdesign(Num, num_vars);

% Initialize storage
H_fulldata = [];
DNN_waveform_optimization = [];

% Main Loop to process each LHS sample
for sample_idx = 1:Num
    % Extract the current h vector for this iteration
    h = h_samples(sample_idx, :); 
    
    % Frequency response storage
    H_fulldata = [H_fulldata ; h];
    
    %%%%% Optimization of Waveform (SCP-QCLP) %%%%%
    % (Reset variables for each new h)
    psi = zeros(1, N);
    phi = -psi;
    epsilon = 10^(-3);
    Q = 100000; %Number of subintervals
    Delta_t = T/Q;
    beta_0_m_sum = 0;
    Delta_beta_0 = epsilon + 1;
    s_SCP_QCLP = sqrt(P_T/N) * ones(1, N);
    
    % Initialize beta comparison
    beta_0_m_sum = 0;
    for q = 1:Q
        beta_0_m_sum = beta_0_m_sum + z(R_s,eta,V_0,N,h,omega,psi,phi,s_SCP_QCLP,q*Delta_t);
    end
    beta_0_m_prev = beta_0_m_sum/Q;

    % SCP-QCLP Iterative Optimization
    while Delta_beta_0 > epsilon
        % Calculate beta_m based on current h
        beta_m = zeros(1,N);
        for q = 1:Q
            beta_m = beta_m + sqrt(2*R_s)/(eta*V_0)*h.*cos(omega.*q*Delta_t)*z(R_s,eta,V_0,N,h,omega,psi,phi,s_SCP_QCLP,q*Delta_t);
        end
        beta_m = beta_m / Q;
        
        % Update amplitudes
        s_SCP_QCLP = sqrt(P_T/sum(beta_m.^2)) * beta_m;
        
        % Convergence check
        beta_0_m_sum = 0;
        for q = 1:Q
            beta_0_m_sum = beta_0_m_sum + z(R_s,eta,V_0,N,h,omega,psi,phi,s_SCP_QCLP,q*Delta_t);
        end
        beta_0_m = beta_0_m_sum/Q;
        Delta_beta_0 = abs(beta_0_m - beta_0_m_prev) / beta_0_m_prev;
        beta_0_m_prev = beta_0_m;
    end
    
    % Store optimized waveform for this specific h
    DNN_waveform_optimization = [DNN_waveform_optimization ; s_SCP_QCLP];
    
    % Progress Display
    if mod(sample_idx, round(Num/10)) == 0
        fprintf('Progress = %d%%\n', round((sample_idx/Num)*100));
    end
end
%{
beta_0_m = 1/T * integral(@(t) z(R_s,eta,V_0,N,h,omega,psi,phi,s_SCP_QCLP,t), 0, T);
beta_m = zeros(1,N);
for index = 1:N
    beta_m(index) = integral(@(t) sqrt(2*R_s)/(eta*V_0)*h(index)*cos(omega(index)*q*Delta_t)*z(R_s,eta,V_0,N,h,omega,psi,phi,s_SCP_QCLP,t), 0, T);
end

Output power
s = s_SCP_QCLP;
AVG = integral(@(t) exp(v_in(R_s,N,h,omega,psi,phi,s,t)/(eta*V_0)), 0, T) / T;
ftn = @(v_out) exp(v_out/(eta*V_0))*(1+v_out/(R_L*I_0)) - AVG;
v_out_SCP_QCLP = 0.2;
sol_SCP_QCLP = fzero(ftn, v_out_SCP_QCLP);
p_out_SCP_QCLP = sol_SCP_QCLP^2 / R_L;
fprintf('Output power in SCP-QCLP: %g\n',p_out_SCP_QCLP);
%}

%%%%%Defined Functions%%%%%
function result = x(N,omega,phi,s,t) %Received microwave
    result = 0;
    for n = 1:N
        result = result + sqrt(2)*s(n)*cos(omega(n)*t+phi(n));
    end
end
function result = y(N,h,omega,psi,phi,s,t) %Received microwave
    result = 0;
    for n = 1:N
        result = result + sqrt(2)*s(n)*h(n)*cos(omega(n)*t+psi(n)+phi(n));
    end
end
function result = z(R_s,eta,V_0,N,h,omega,psi,phi,s,t) %output voltage
    result = exp(sqrt(R_s)*y(N,h,omega,psi,phi,s,t)/(eta*V_0));
end
function result = v_s(R_s,N,h,omega,psi,phi,s,t) %Voltage source or rectenna
    result = 2*sqrt(R_s)*y(N,h,omega,psi,phi,s,t);
end
function result = v_in(R_s,N,h,omega,psi,phi,s,t) %Input voltage of rectenna
    result = sqrt(R_s)*y(N,h,omega,psi,phi,s,t);
end
function result = U_t(theta)
    result = cos(theta) ^ 3; %Only when 0<theta<90
end
function result = Gain_t(inputTheta, inputPhi)
    data = load('/Users/hyunjune/Desktop/Research/R&E Research/Data/Antenna/Antenna_pattern.txt');
    theta = data(:, 1);
    phi = data(:, 2);
    F = data(:, 3);
    interpolatedF = scatteredInterpolant(theta, phi, F, 'natural', 'none');
    result = interpolatedF(inputTheta, inputPhi);
end
function result = U_r(theta)
    result = cos(theta) ^ 3; %Only when 0<theta<90
end
function result = Gain_r(inputTheta, inputPhi)
    data = load('/Users/hyunjune/Desktop/Research/R&E Research/Data/Antenna/Antenna_pattern.txt');
    theta = data(:, 1);
    phi = data(:, 2);
    F = data(:, 3);
    interpolatedF = scatteredInterpolant(theta, phi, F, 'natural', 'none');
    result = interpolatedF(inputTheta, inputPhi);
end