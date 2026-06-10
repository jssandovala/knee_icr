clear all
close all
clc

load('icr_cross_fourbar.mat')
load('icr_geometric_method.mat')


%load('icr_cross_fourbar_optimized.mat')


geo_icr = icr_points;
fourbar_icr = ICR;
%fourbar_icr = ICR_opt;

% Remove NaN / Inf rows
geo_icr = geo_icr(all(isfinite(geo_icr),2),:);
fourbar_icr = fourbar_icr(all(isfinite(fourbar_icr),2),:);

scale_factor = 10;
geo_icr = scale_factor * geo_icr;


% Center curves
geo_centered = geo_icr - geo_icr(1,:);
fourbar_centered = fourbar_icr - fourbar_icr(1,:);

disp('First centered points:')
disp(geo_centered(1,:))
disp(fourbar_centered(1,:))

% Contour error
D = pdist2(fourbar_centered, geo_centered);

min_fourbar_to_geo = min(D,[],2);
min_geo_to_fourbar = min(D,[],1);

contour_error = mean([min_fourbar_to_geo.^2; ...
                      min_geo_to_fourbar'.^2]);

contour_rmse = sqrt(contour_error)

% Plot
figure;
plot(geo_centered(:,1), geo_centered(:,2), 'o', 'LineWidth', 1.5)
hold on
plot(fourbar_centered(:,1), fourbar_centered(:,2), 'x', 'LineWidth', 1.5)
xlabel('X_{ICR} (mm)')
ylabel('Y_{ICR} (mm)')
legend('Geometric ICR','Cross four-bar ICR')
title('Comparing recentered ICR curves')
grid on
axis equal

% plotting the each flexion-extension angle related to the points

% theta_icr_deg is loaded from icr_geometric_method.mat
% It has one angle for each geometric ICR point:
% geo_centered(k,:) corresponds to theta_icr_deg(k)

step = 1;   % 1 = label every point, 5 = label every 5th point

for k = 1:step:length(theta_icr_deg)

    text(geo_centered(k,1), ...
         geo_centered(k,2), ...
         sprintf('%.1f°', theta_icr_deg(k)), ...
         'FontSize', 8);

end

% Plot
figure;
plot(geo_centered(:,1), geo_centered(:,2), 'o', 'LineWidth', 1.5)
hold on
plot(fourbar_centered(:,1), fourbar_centered(:,2), 'x', 'LineWidth', 1.5)

% plotting each flexion-extension angle related to the points
step = 1;

for k = 1:step:length(theta_icr_deg)

    text(geo_centered(k,1), ...
         geo_centered(k,2), ...
         sprintf('%.1f°', theta_icr_deg(k)), ...
         'FontSize', 8);

end

xlabel('X_{ICR} (mm)')
ylabel('Y_{ICR} (mm)')
legend('Geometric ICR','Cross four-bar ICR')
title('Comparing recentered ICR curves')
grid on
axis equal
