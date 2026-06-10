clear;
close all;
clc;

% Load CSV data

extract_data = readcell('Subject 1.csv');

theta = cell2mat(extract_data(4:end,2));   % TF F(+)E
x_AP  = cell2mat(extract_data(4:end,6));   % TF A(+)P
y_SI  = cell2mat(extract_data(4:end,7));   % TF S(+)I

% Remove NaN values

valid_idx = ~(isnan(theta) | isnan(x_AP) | isnan(y_SI));

theta = theta(valid_idx);
x_AP  = x_AP(valid_idx);
y_SI  = y_SI(valid_idx);

% Convert angle to radians
theta = deg2rad(theta);

x = x_AP;
y = y_SI;

disp([length(theta), length(x), length(y)])

% Smoothing
theta_f = smoothdata(theta,'movmean',7);
x_f     = smoothdata(x,'movmean',7);
y_f     = smoothdata(y,'movmean',7);

% Distance between tibia-fixed points
l = 50; % mm

t = 1:length(theta);

% Storage variables
icr_points = [];
t_icr = [];

A_k_all = [];
A_k1_all = [];
B_k_all = [];
B_k1_all = [];

% Main loop
for i = 1:length(theta)-1

    xk = x_f(i);
    yk = y_f(i);
    thetak = theta_f(i);

    xk1 = x_f(i+1);
    yk1 = y_f(i+1);
    thetak1 = theta_f(i+1);

    % Point A
    A_k  = [xk; yk];
    A_k1 = [xk1; yk1];

    % Point B
    B_k  = [l*sin(thetak)+xk;
            -l*cos(thetak)+yk];

    B_k1 = [l*sin(thetak1)+xk1;
            -l*cos(thetak1)+yk1];

    % Displacements
    dA = A_k1 - A_k;
    dB = B_k1 - B_k;

    % Angle validity check
    if thetak <= deg2rad(0) || thetak >= deg2rad(100)
        continue
    end

    if thetak1 <= deg2rad(0) || thetak1 >= deg2rad(100)
        continue
    end

    % Small displacement rejection
    if norm(dA) < 1e-3 || norm(dB) < 1e-3
        continue
    end

    % Normal vectors
    nA = [-dA(2); dA(1)];
    nB = [-dB(2); dB(1)];

    % Midpoints
    mA = (A_k + A_k1)/2;
    mB = (B_k + B_k1)/2;

    % Linear system
    N = [nA(1), -nB(1);
         nA(2), -nB(2)];

    M = [mB(1)-mA(1);
         mB(2)-mA(2)];

    % Parallel line check
    if abs(det(N)) < 2.5e-2
        continue
    end

    % Solve intersection
    lambda = N\M;

    lambda1 = lambda(1);

    % ICR point
    icr = mA + lambda1*nA;

    % Large outlier rejection
    if norm(icr) > 10000
        continue
    end

    % Store data
    icr_points = [icr_points; icr'];

    t_icr = [t_icr; t(i)];

    A_k_all  = [A_k_all; A_k'];
    A_k1_all = [A_k1_all; A_k1'];

    B_k_all  = [B_k_all; B_k'];
    B_k1_all = [B_k1_all; B_k1'];
end

% Numerical data table
theta_icr_deg = rad2deg(theta_f(t_icr));

x_icr_source = x_f(t_icr);
y_icr_source = y_f(t_icr);

% Save MAT files
save('icr_geometric_method.mat', ...
    'icr_points', ...
    't_icr', ...
    'theta_icr_deg', ...
    'A_k_all', ...
    'A_k1_all', ...
    'B_k_all', ...
    'B_k1_all');

% Plot ICR trajectory
figure;
plot(icr_points(:,1), icr_points(:,2),'o-','LineWidth',1.5)

xlabel('AP translation (mm)')
ylabel('SI translation (mm)')
title('Geometric method of finding ICR')

grid on
axis equal

% Time plots
figure;

plot(t_icr, icr_points(:,1),'LineWidth',1.5)
hold on

plot(t_icr, icr_points(:,2),'LineWidth',1.5)


xlabel('Frame index')
ylabel('ICR coordinates (mm)')

legend('x ICR','y ICR')

title('ICR coordinates vs time')

grid on


% same ICR trjaectory but each point shows the flexion extension angle

theta_icr_deg = rad2deg(theta_f(t_icr));

figure;

scatter( ...
    icr_points(:,1), ...
    icr_points(:,2), ...
    60, ...
    theta_icr_deg, ...
    'filled')

hold on

% Label every 5th point
step = 1;

for k = 1:step:length(theta_icr_deg)

    text( ...
        icr_points(k,1), ...
        icr_points(k,2), ...
        sprintf('%.1f°',theta_icr_deg(k)), ...
        'FontSize',8)

end

xlabel('AP translation (mm)')
ylabel('SI translation (mm)')

title('ICR trajectory with corresponding flexion-extension angle')

cb = colorbar;
ylabel(cb,'Flexion-extension angle (deg)')

grid on
axis equal

