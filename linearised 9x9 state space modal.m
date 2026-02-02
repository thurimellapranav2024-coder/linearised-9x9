%% ============================================================
%  RC PLANE STABILITY ANALYSIS - IMPROVED VERSION
% ============================================================
clc; clear; close all;

%% ----- AIRCRAFT SPECIFICATIONS -----
m = 1.6;            % kg
S = 0.1950;        % m²
cbar = 0.19500;     % m
b = 1.000;         % m
rho = 1.225;        % kg/m³
g = 9.81;           % m/s²

% Trim
alpha0 = 1.50*pi/180;
V0 = 10.80;
U0 = V0*cos(alpha0);
W0 = V0*sin(alpha0);
theta0 = alpha0;
qbar = 0.5*rho*V0^2;

%% ----- XFLR5/AVL DERIVATIVES -----
% Longitudinal
CLa = 4.360439;
CLq = 8.497636;
Cma = -1.073278;
Cmq = -12.736905;
% Lateral-Directional
CYb = -0.379978;
CYr = 0.345402;
Clb = -0.130082;
Clp = -0.391819;
Clr = 0.298907;
Cnb = 0.168379;
Cnr = -0.204494;

%% ----- CONVERT TO BODY AXES -----
% Non-dimensional derivatives from AVL
% Longitudinal
Xu = -0.05;      % Typically small negative
Xw = 0.02;       % Typically small
Zu = -0.3;       % Typically negative
Zw = -CLa;       % Important: Zw = -CLa for small angles
Zq = -CLq;
M_w = Cma;
M_q = Cmq;
% Lateral
Y_v = CYb;
Y_r = CYr;
L_v = Clb;
L_p = Clp;
L_r = Clr;
N_v = Cnb;
N_r = Cnr;
% Cross-coupling (small, can be zero initially)
Y_p = 0.0;
M_u = 0.01;
N_p = -0.1;
X_q = 0.0;

%% ----- CONVERT TO DIMENSIONAL -----
% Force derivatives divided by mass
X_u = qbar*S*Xu / (m*V0);
X_w = qbar*S*Xw / m;
X_q = qbar*S*cbar*X_q / (m*V0);
Z_u = qbar*S*Zu / (m*V0);
Z_w = qbar*S*Zw / m;
Z_q = qbar*S*cbar*Zq / (m*V0);
Y_v = qbar*S*Y_v / m;
Y_p = qbar*S*b*Y_p / (m*2*V0);
Y_r = qbar*S*b*Y_r / (m*2*V0);

% Moment derivatives divided by inertia
Ixx = 0.0364590;
Iyy = 0.0383657;
Izz = 0.072;

M_u = qbar*S*cbar*M_u / (Iyy*V0);
M_w = qbar*S*cbar*M_w / Iyy;
M_q = qbar*S*cbar^2*M_q / (Iyy*V0);
L_v = qbar*S*b*L_v / Ixx;
L_p = qbar*S*b^2*L_p / (Ixx*2*V0);
L_r = qbar*S*b^2*L_r / (Ixx*2*V0);
N_v = qbar*S*b*N_v / Izz;
N_p = qbar*S*b^2*N_p / (Izz*2*V0);
N_r = qbar*S*b^2*N_r / (Izz*2*V0);

%% ----- BUILD 9×9 A-MATRIX -----
% States: [u, v, w, p, q, r, phi, theta, psi]
A = zeros(9,9);

% Longitudinal equations (u, w, q, theta)
A(1,1) = X_u;     A(1,3) = X_w;     A(1,5) = X_q - W0;     A(1,8) = -g*cos(theta0);
A(3,1) = Z_u;     A(3,3) = Z_w;     A(3,5) = Z_q + U0;     A(3,8) = -g*sin(theta0);
A(5,1) = M_u;     A(5,3) = M_w;     A(5,5) = M_q;
A(8,5) = 1;       % theta_dot = q

% Lateral equations (v, p, r, phi, psi)
A(2,2) = Y_v;     A(2,4) = Y_p + W0; A(2,6) = Y_r - U0;     A(2,7) = g*cos(theta0);
A(4,2) = L_v;     A(4,4) = L_p;      A(4,6) = L_r;
A(6,2) = N_v;     A(6,4) = N_p;      A(6,6) = N_r;
A(7,4) = 1;       A(7,6) = sin(theta0);  % phi_dot = p + r*tan(theta) ~ p + r*theta
A(9,6) = 1;       % psi_dot = r/cos(theta) ~ r

%% ----- EIGENVALUE ANALYSIS -----
eigvals = eig(A);
tol = 1e-10;  % Tolerance for identifying real vs complex

fprintf('================================================\n');
fprintf('RC PLANE DYNAMIC STABILITY ANALYSIS\n');
fprintf('================================================\n\n');

% Display all eigenvalues
fprintf('ALL EIGENVALUES:\n');
fprintf('----------------\n');
for i = 1:9
    if abs(imag(eigvals(i))) < tol
        fprintf('λ%d = %9.6f\n', i, real(eigvals(i)));
    else
        fprintf('λ%d = %9.6f %+9.6fi\n', i, real(eigvals(i)), imag(eigvals(i)));
    end
end

%% ----- ROBUST MODE IDENTIFICATION -----
fprintf('\n================================================\n');
fprintf('CLASSICAL AIRCRAFT MODES\n');
fprintf('================================================\n\n');

% Separate real and complex eigenvalues
complex_indices = abs(imag(eigvals)) > tol;
real_indices = ~complex_indices;

complex_eigs = eigvals(complex_indices);
real_eigs = eigvals(real_indices);

% Sort complex pairs by magnitude (natural frequency)
[~, idx] = sort(abs(complex_eigs), 'descend');
complex_eigs = complex_eigs(idx);

% Sort real by magnitude
real_eigs = sort(real_eigs, 'descend');

mode_number = 1;

%% ----- PROCESS COMPLEX MODES -----
if ~isempty(complex_eigs)
    fprintf('OSCILLATORY MODES:\n');
    fprintf('------------------\n');
    
    % Process complex conjugate pairs
    i = 1;
    while i <= length(complex_eigs)
        if imag(complex_eigs(i)) > 0
            % Take the negative imaginary part version
            lambda = complex_eigs(i+1);
        else
            lambda = complex_eigs(i);
        end
        
        real_part = real(lambda);
        imag_part = abs(imag(lambda));
        omega_n = abs(lambda);
        zeta = -real_part / omega_n;
        freq_hz = omega_n / (2*pi);
        period = 2*pi / imag_part;
        
        % Only calculate time constants if meaningful
        if abs(real_part) > 1e-10
            time_constant = 1 / abs(real_part);
            half_life = time_constant * log(2);
            double_time = log(2) / real_part;  % Only if positive
            
            if real_part < 0
                fprintf('MODE %d (Damped):\n', mode_number);
                fprintf('  λ = %.6f ± %.6fi\n', real_part, imag_part);
                fprintf('  ω_n = %.4f rad/s, ζ = %.4f\n', omega_n, zeta);
                fprintf('  f = %.4f Hz, T = %.3f s\n', freq_hz, period);
                fprintf('  τ = %.3f s, T_½ = %.3f s\n\n', time_constant, half_life);
            else
                fprintf('MODE %d (Divergent):\n', mode_number);
                fprintf('  λ = %.6f ± %.6fi\n', real_part, imag_part);
                fprintf('  ω_n = %.4f rad/s, ζ = %.4f (negative damping)\n', omega_n, zeta);
                fprintf('  f = %.4f Hz, T = %.3f s\n', freq_hz, period);
                fprintf('  Time to double = %.3f s\n\n', double_time);
            end
        else
            fprintf('MODE %d (Neutrally Stable):\n', mode_number);
            fprintf('  λ = ±%.6fi\n', imag_part);
            fprintf('  ω_n = %.4f rad/s, ζ = 0.0000\n', imag_part);
            fprintf('  f = %.4f Hz, T = %.3f s\n\n', imag_part/(2*pi), period);
        end
        
        mode_number = mode_number + 1;
        i = i + 2;  % Skip conjugate pair
    end
end

%% ----- PROCESS REAL MODES -----
if ~isempty(real_eigs)
    fprintf('NON-OSCILLATORY MODES:\n');
    fprintf('----------------------\n');
    
    for i = 1:length(real_eigs)
        lambda = real_eigs(i);
        
        if abs(lambda) > 1e-10
            if lambda < 0
                time_constant = -1/lambda;
                half_life = time_constant * log(2);
                
                fprintf('MODE %d (Convergent):\n', mode_number);
                fprintf('  λ = %.6f\n', lambda);
                fprintf('  τ = %.3f s, T_½ = %.3f s\n\n', time_constant, half_life);
            else
                double_time = log(2)/lambda;
                
                fprintf('MODE %d (Divergent):\n', mode_number);
                fprintf('  λ = %.6f\n', lambda);
                fprintf('  Time to double = %.3f s\n\n', double_time);
            end
        else
            fprintf('MODE %d (Neutrally Stable):\n', mode_number);
            fprintf('  λ = 0.000000\n');
            fprintf('  Infinite time constant\n\n');
        end
        
        mode_number = mode_number + 1;
    end
end

%% ----- AUTOMATIC MODE CLASSIFICATION -----
fprintf('================================================\n');
fprintf('AUTOMATED MODE CLASSIFICATION\n');
fprintf('================================================\n\n');

% Reset mode counter for classification
mode_counter = 1;

% 1. Identify Short Period (high frequency longitudinal)
if length(complex_eigs) >= 2
    % First complex mode is typically short period (highest frequency)
    sp = complex_eigs(1);
    if imag(sp) < 0  % Take the one with positive imaginary part
        sp = complex_eigs(2);
    end
    
    if abs(imag(sp)) > 1  % Short period > 1 rad/s typically
        fprintf('1. SHORT PERIOD MODE:\n');
        fprintf('   λ = %.4f ± %.4fi\n', real(sp), abs(imag(sp)));
        fprintf('   ω_n = %.3f rad/s, ζ = %.3f\n', abs(sp), -real(sp)/abs(sp));
        fprintf('   Period = %.3f s\n', 2*pi/abs(imag(sp)));
        if real(sp) < 0
            fprintf('   Time to half amplitude = %.3f s\n\n', log(2)/abs(real(sp)));
        else
            fprintf('   Time to double amplitude = %.3f s\n\n', log(2)/real(sp));
        end
    end
end

% 2. Identify Phugoid (low frequency longitudinal)
if length(complex_eigs) >= 4
    % Look for low frequency longitudinal mode
    for i = 1:length(complex_eigs)
        if imag(complex_eigs(i)) > 0
            lambda = complex_eigs(i);
            if abs(imag(lambda)) < 1  % Phugoid < 1 rad/s typically
                fprintf('2. PHUGOID MODE:\n');
                fprintf('   λ = %.5f ± %.5fi\n', real(lambda), imag(lambda));
                fprintf('   ω_n = %.4f rad/s, ζ = %.4f\n', abs(lambda), -real(lambda)/abs(lambda));
                fprintf('   Period = %.2f s\n', 2*pi/imag(lambda));
                if real(lambda) < 0
                    fprintf('   Time to half amplitude = %.1f s\n\n', log(2)/abs(real(lambda)));
                else
                    fprintf('   Time to double amplitude = %.1f s\n\n', log(2)/real(lambda));
                end
                break;
            end
        end
    end
end

% 3. Identify Dutch Roll (lateral-directional oscillation)
if length(complex_eigs) >= 4
    % Find lateral oscillation (typically 0.5-5 rad/s)
    for i = 1:length(complex_eigs)
        if imag(complex_eigs(i)) > 0
            lambda = complex_eigs(i);
            freq = abs(imag(lambda));
            if freq > 0.3 && freq < 5  % Dutch roll frequency range
                fprintf('3. DUTCH ROLL MODE:\n');
                fprintf('   λ = %.4f ± %.4fi\n', real(lambda), imag(lambda));
                fprintf('   ω_n = %.3f rad/s, ζ = %.3f\n', abs(lambda), -real(lambda)/abs(lambda));
                fprintf('   Period = %.3f s\n', 2*pi/imag(lambda));
                if real(lambda) < 0
                    fprintf('   Time to half amplitude = %.3f s\n\n', log(2)/abs(real(lambda)));
                else
                    fprintf('   Time to double amplitude = %.3f s\n\n', log(2)/real(lambda));
                end
                break;
            end
        end
    end
end

% 4. Identify Roll Subsidence (large negative real)
if ~isempty(real_eigs)
    % Look for large negative eigenvalue (fast convergence)
    for i = 1:length(real_eigs)
        if real_eigs(i) < -0.5  % Roll subsidence is typically fast
            fprintf('4. ROLL SUBSIDENCE MODE:\n');
            fprintf('   λ = %.4f\n', real_eigs(i));
            fprintf('   τ = %.3f s\n', -1/real_eigs(i));
            fprintf('   Time to half amplitude = %.3f s\n\n', log(2)/abs(real_eigs(i)));
            break;
        end
    end
end

% 5. Identify Spiral Mode (small real eigenvalue)
if ~isempty(real_eigs)
    % Look for small eigenvalue (slow mode)
    for i = 1:length(real_eigs)
        lambda = real_eigs(i);
        if abs(lambda) < 0.1 && lambda ~= 0
            if lambda < 0
                fprintf('5. SPIRAL MODE (Convergent):\n');
                fprintf('   λ = %.5f\n', lambda);
                fprintf('   τ = %.1f s\n', -1/lambda);
                fprintf('   Time to half amplitude = %.1f s\n\n', log(2)/abs(lambda));
            else
                fprintf('5. SPIRAL MODE (Divergent):\n');
                fprintf('   λ = %.5f\n', lambda);
                fprintf('   Time to double amplitude = %.1f s\n\n', log(2)/lambda);
            end
            break;
        end
    end
end

%% ----- ENHANCED SUMMARY TABLE -----
fprintf('\n================================================\n');
fprintf('ENHANCED SUMMARY TABLE\n');
fprintf('================================================\n\n');

fprintf('%-18s %-12s %-12s %-12s %-10s %-10s %-12s\n', ...
    'Mode', 'Real(λ)', 'Imag(λ)', 'ωn', 'ζ', 'Period', 'T_½/T_double');
fprintf('%s\n', repmat('-', 88, 1));

% Process all modes for table
all_modes_sorted = sort(eigvals, 'descend', 'ComparisonMethod', 'real');
row = 1;

for i = 1:length(all_modes_sorted)
    lambda = all_modes_sorted(i);
    
    if abs(imag(lambda)) < tol
        % Real mode
        if abs(lambda) > 1e-10
            if lambda < 0
                tau = -1/lambda;
                half_life = tau * log(2);
                fprintf('%-18s %-12.4f %-12s %-12s %-10s %-10s %-12.3f s\n', ...
                    sprintf('Real Mode %d', row), real(lambda), '-', '-', '-', '-', half_life);
            else
                double_time = log(2)/lambda;
                fprintf('%-18s %-12.4f %-12s %-12s %-10s %-10s %-12.3f s\n', ...
                    sprintf('Real Mode %d', row), real(lambda), '-', '-', '-', '-', double_time);
            end
        end
    else
        % Complex mode (only show once per pair)
        if imag(lambda) > 0
            omega_n = abs(lambda);
            zeta = -real(lambda)/omega_n;
            period = 2*pi/imag(lambda);
            
            if abs(real(lambda)) > 1e-10
                if real(lambda) < 0
                    half_life = log(2)/abs(real(lambda));
                    time_str = sprintf('%.3f s', half_life);
                else
                    double_time = log(2)/real(lambda);
                    time_str = sprintf('%.3f s', double_time);
                end
            else
                time_str = '∞';
            end
            
            fprintf('%-18s %-12.4f %-12.4f %-12.4f %-10.4f %-10.3f %-12s\n', ...
                sprintf('Complex Mode %d', row), real(lambda), imag(lambda), ...
                omega_n, zeta, period, time_str);
        end
    end
    
    row = row + 1;
end

%% ----- STABILITY MARGINS -----
fprintf('\n================================================\n');
fprintf('STABILITY MARGINS\n');
fprintf('================================================\n\n');

% Count stable/unstable modes
stable_count = sum(real(eigvals) < -tol);
unstable_count = sum(real(eigvals) > tol);
neut_count = sum(abs(real(eigvals)) < tol);

fprintf('Total Eigenvalues: %d\n', length(eigvals));
fprintf('Stable modes:      %d (negative real part)\n', stable_count);
fprintf('Unstable modes:    %d (positive real part)\n', unstable_count);
fprintf('Neutral modes:     %d (zero real part)\n\n', neut_count);

% Stability criterion
if unstable_count == 0
    if neut_count == 0
        fprintf('✓ SYSTEM IS ASYMPTOTICALLY STABLE\n');
    else
        fprintf('✓ SYSTEM IS MARGINALLY STABLE\n');
    end
else
    fprintf('✗ SYSTEM IS UNSTABLE\n');
    fprintf('   Number of unstable modes: %d\n', unstable_count);
end

%% ----- SYSTEM CHARACTERISTICS -----
fprintf('\n================================================\n');
fprintf('SYSTEM CHARACTERISTICS\n');
fprintf('================================================\n\n');

% Natural frequencies and damping for all complex modes
complex_pairs = complex_eigs(imag(complex_eigs) > 0);
if ~isempty(complex_pairs)
    fprintf('OSCILLATORY MODES:\n');
    for i = 1:length(complex_pairs)
        lambda = complex_pairs(i);
        wn = abs(lambda);
        zeta = -real(lambda)/wn;
        freq_hz = wn/(2*pi);
        period = 2*pi/imag(lambda);
        
        fprintf('Mode %d: ω_n = %.3f rad/s, f = %.3f Hz\n', i, wn, freq_hz);
        fprintf('        ζ = %.4f, Period = %.3f s\n', zeta, period);
        
        if abs(real(lambda)) > 1e-10
            if real(lambda) < 0
                fprintf('        Settling time (2%%): %.2f s\n\n', 4/(zeta*wn));
            else
                fprintf('        Time to double amplitude: %.2f s\n\n', log(2)/real(lambda));
            end
        else
            fprintf('        Persists indefinitely\n\n');
        end
    end
end

fprintf('================================================\n');
fprintf('ANALYSIS COMPLETE\n');
fprintf('================================================\n');