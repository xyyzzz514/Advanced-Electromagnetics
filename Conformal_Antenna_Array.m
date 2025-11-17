% Matlab Programme for Cylindrical Conformal Antenna Array
% Radiation Pattern and Geometry Visualization
% NOV 17, 2025
% AUTHOR: AJEET KUMAR

clc;
close all;
clear all;

%% Antenna Array Parameters
fprintf('=== Cylindrical Conformal Antenna Array ===\n\n');

% Cylinder dimensions
R = input('Enter cylinder radius in wavelengths (default 2): ');
if isempty(R)
    R = 2;  % Radius in wavelengths
end

H = input('Enter cylinder height in wavelengths (default 4): ');
if isempty(H)
    H = 4;  % Height in wavelengths
end

% Array configuration
N_phi = input('Enter number of elements around circumference (default 8): ');
if isempty(N_phi)
    N_phi = 8;  % Number of elements in azimuthal direction
end

N_z = input('Enter number of elements along height (default 4): ');
if isempty(N_z)
    N_z = 4;   % Number of elements in vertical direction
end

% Beam steering angles
theta_scan = input('Enter elevation scan angle in degrees (default 90): ');
if isempty(theta_scan)
    theta_scan = 90;  % Elevation angle (degrees)
end

phi_scan = input('Enter azimuth scan angle in degrees (default 0): ');
if isempty(phi_scan)
    phi_scan = 0;     % Azimuth angle (degrees)
end

% Convert to radians
theta_scan_rad = theta_scan * pi/180;
phi_scan_rad = phi_scan * pi/180;

%% Element Positions on Cylindrical Surface

% Angular positions (phi direction)
phi_elem = linspace(0, 2*pi*(N_phi-1)/N_phi, N_phi);

% Vertical positions (z direction)
z_elem = linspace(-H/2, H/2, N_z);

% Create meshgrid for all element positions
[PHI_elem, Z_elem] = meshgrid(phi_elem, z_elem);

% Convert to Cartesian coordinates
X_elem = R * cos(PHI_elem);
Y_elem = R * sin(PHI_elem);

% Total number of elements
N_total = N_phi * N_z;
fprintf('\nTotal number of antenna elements: %d\n', N_total);
fprintf('Cylinder radius: %.2f wavelengths\n', R);
fprintf('Cylinder height: %.2f wavelengths\n', H);
fprintf('Beam steering: Theta = %d deg, Phi = %d deg\n\n', theta_scan, phi_scan);

%% Radiation Pattern Calculation

% Define observation angles
theta = linspace(0, pi, 181);      % Elevation angle (0 to 180 degrees)
phi = linspace(0, 2*pi, 361);      % Azimuth angle (0 to 360 degrees)
[THETA, PHI] = meshgrid(theta, phi);

% Wavenumber
k = 2*pi;  % Since distances are in wavelengths

% Initialize array factor
AF = zeros(size(THETA));

% Calculate array factor with beam steering
for idx_z = 1:N_z
    for idx_phi = 1:N_phi
        % Element position
        x_n = X_elem(idx_z, idx_phi);
        y_n = Y_elem(idx_z, idx_phi);
        z_n = Z_elem(idx_z, idx_phi);
        phi_n = PHI_elem(idx_z, idx_phi);

        % Position vector
        r_n = [x_n; y_n; z_n];

        % Calculate phase shift for each observation direction
        kx = k * sin(THETA) .* cos(PHI);
        ky = k * sin(THETA) .* sin(PHI);
        kz = k * cos(THETA);

        % Phase at element position
        phase = kx*x_n + ky*y_n + kz*z_n;

        % Phase shift for beam steering
        phase_steer = k * (sin(theta_scan_rad)*cos(phi_scan_rad)*x_n + ...
                          sin(theta_scan_rad)*sin(phi_scan_rad)*y_n + ...
                          cos(theta_scan_rad)*z_n);

        % Element pattern (assuming omnidirectional in tangential plane)
        % For cylindrical array, element points radially outward
        element_normal = [cos(phi_n); sin(phi_n); 0];
        obs_direction = [sin(THETA).*cos(PHI); sin(THETA).*sin(PHI); cos(THETA)];

        % Cosine pattern (element pattern)
        element_pattern = zeros(size(THETA));
        for ii = 1:size(THETA,1)
            for jj = 1:size(THETA,2)
                obs_vec = [sin(THETA(ii,jj))*cos(PHI(ii,jj));
                          sin(THETA(ii,jj))*sin(PHI(ii,jj));
                          cos(THETA(ii,jj))];
                dot_prod = dot(element_normal, obs_vec);
                element_pattern(ii,jj) = max(dot_prod, 0);  % Only forward radiation
            end
        end

        % Add contribution to array factor
        AF = AF + element_pattern .* exp(1i * (phase - phase_steer));
    end
end

% Normalize array factor
AF_mag = abs(AF);
AF_norm = AF_mag / max(AF_mag(:));

% Convert to dB
AF_dB = 20*log10(AF_norm + 1e-6);
AF_dB = max(AF_dB, -40);  % Limit minimum to -40 dB

%% 3D Visualization of Antenna Geometry

figure('Name', 'Conformal Antenna Array Geometry', 'Position', [100 100 1000 800]);

% Plot cylinder surface
[X_cyl, Y_cyl, Z_cyl] = cylinder(R, 50);
Z_cyl = Z_cyl * H - H/2;

surf(X_cyl, Y_cyl, Z_cyl, 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'FaceColor', 'cyan');
hold on;

% Plot antenna elements
plot3(X_elem(:), Y_elem(:), Z_elem(:), 'ro', 'MarkerSize', 10, 'MarkerFaceColor', 'r', 'LineWidth', 2);

% Plot element normals (pointing direction)
scale = 0.3;
for idx_z = 1:N_z
    for idx_phi = 1:N_phi
        x_n = X_elem(idx_z, idx_phi);
        y_n = Y_elem(idx_z, idx_phi);
        z_n = Z_elem(idx_z, idx_phi);
        phi_n = PHI_elem(idx_z, idx_phi);

        % Normal direction
        nx = cos(phi_n) * scale;
        ny = sin(phi_n) * scale;

        quiver3(x_n, y_n, z_n, nx, ny, 0, 'b', 'LineWidth', 1.5, 'MaxHeadSize', 0.5);
    end
end

% Plot beam direction
beam_dir_scale = R * 1.5;
beam_x = beam_dir_scale * sin(theta_scan_rad) * cos(phi_scan_rad);
beam_y = beam_dir_scale * sin(theta_scan_rad) * sin(phi_scan_rad);
beam_z = beam_dir_scale * cos(theta_scan_rad);
quiver3(0, 0, 0, beam_x, beam_y, beam_z, 'g', 'LineWidth', 3, 'MaxHeadSize', 0.3);

xlabel('X (\lambda)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Y (\lambda)', 'FontSize', 12, 'FontWeight', 'bold');
zlabel('Z (\lambda)', 'FontSize', 12, 'FontWeight', 'bold');
title(sprintf('Cylindrical Conformal Array: %dx%d Elements\nBeam Direction: \\theta=%d°, \\phi=%d°', ...
      N_z, N_phi, theta_scan, phi_scan), 'FontSize', 14, 'FontWeight', 'bold');
legend('Cylinder Surface', 'Antenna Elements', 'Element Normals', 'Beam Direction', 'Location', 'best');
grid on;
axis equal;
view(45, 30);
colormap(jet);

%% 3D Radiation Pattern

figure('Name', '3D Radiation Pattern', 'Position', [150 150 1000 800]);

% Convert to spherical coordinates for 3D plot
U = AF_norm .* sin(THETA) .* cos(PHI);
V = AF_norm .* sin(THETA) .* sin(PHI);
W = AF_norm .* cos(THETA);

surf(U, V, W, AF_dB, 'EdgeColor', 'none');
hold on;

xlabel('X', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Y', 'FontSize', 12, 'FontWeight', 'bold');
zlabel('Z', 'FontSize', 12, 'FontWeight', 'bold');
title(sprintf('3D Radiation Pattern\nCylindrical Conformal Array (%dx%d)', N_z, N_phi), ...
      'FontSize', 14, 'FontWeight', 'bold');
colorbar('FontSize', 11);
caxis([-40 0]);
colormap(jet);
axis equal;
view(45, 30);
grid on;

%% 2D Radiation Pattern - Elevation Cut (Phi = phi_scan)

figure('Name', '2D Radiation Patterns', 'Position', [200 200 1200 500]);

% Elevation cut at phi = phi_scan
subplot(1, 2, 1);
phi_cut_idx = round(phi_scan/360 * length(phi)) + 1;
if phi_cut_idx > length(phi)
    phi_cut_idx = 1;
end
elevation_pattern = AF_dB(phi_cut_idx, :);
theta_deg = theta * 180/pi;

polarplot(theta, AF_norm(phi_cut_idx, :), 'b-', 'LineWidth', 2);
hold on;
title(sprintf('Elevation Pattern (\\phi = %d°)', phi_scan), 'FontSize', 12, 'FontWeight', 'bold');
ax = gca;
ax.ThetaZeroLocation = 'top';
ax.ThetaDir = 'clockwise';

% Azimuth cut at theta = theta_scan
subplot(1, 2, 2);
theta_cut_idx = round(theta_scan/180 * length(theta)) + 1;
if theta_cut_idx > length(theta)
    theta_cut_idx = length(theta);
end
azimuth_pattern = AF_dB(:, theta_cut_idx);
phi_deg = phi * 180/pi;

polarplot(phi, AF_norm(:, theta_cut_idx), 'r-', 'LineWidth', 2);
title(sprintf('Azimuth Pattern (\\theta = %d°)', theta_scan), 'FontSize', 12, 'FontWeight', 'bold');

%% 2D Rectangular Plot - dB Scale

figure('Name', 'Radiation Pattern in dB', 'Position', [250 250 1200 500]);

% Elevation pattern
subplot(1, 2, 1);
plot(theta_deg, elevation_pattern, 'b-', 'LineWidth', 2);
grid on;
xlabel('Theta (degrees)', 'FontSize', 11, 'FontWeight', 'bold');
ylabel('Normalized Gain (dB)', 'FontSize', 11, 'FontWeight', 'bold');
title(sprintf('Elevation Pattern (\\phi = %d°)', phi_scan), 'FontSize', 12, 'FontWeight', 'bold');
ylim([-40 0]);
xlim([0 180]);

% Azimuth pattern
subplot(1, 2, 2);
plot(phi_deg, azimuth_pattern, 'r-', 'LineWidth', 2);
grid on;
xlabel('Phi (degrees)', 'FontSize', 11, 'FontWeight', 'bold');
ylabel('Normalized Gain (dB)', 'FontSize', 11, 'FontWeight', 'bold');
title(sprintf('Azimuth Pattern (\\theta = %d°)', theta_scan), 'FontSize', 12, 'FontWeight', 'bold');
ylim([-40 0]);
xlim([0 360]);

%% Contour Plot of Radiation Pattern

figure('Name', 'Radiation Pattern Contour', 'Position', [300 300 800 600]);

[X_pat, Y_pat] = meshgrid(phi*180/pi, theta*180/pi);
contourf(X_pat, Y_pat, AF_dB', 20, 'LineColor', 'none');
colorbar('FontSize', 11);
caxis([-40 0]);
xlabel('Azimuth Angle \phi (degrees)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Elevation Angle \theta (degrees)', 'FontSize', 12, 'FontWeight', 'bold');
title(sprintf('Radiation Pattern Contour Plot\nCylindrical Conformal Array (%dx%d)', N_z, N_phi), ...
      'FontSize', 14, 'FontWeight', 'bold');
colormap(jet);
grid on;

%% Calculate and Display Performance Metrics

% Find maximum gain location
[max_gain, max_idx] = max(AF_norm(:));
[max_phi_idx, max_theta_idx] = ind2sub(size(AF_norm), max_idx);
max_theta_deg = theta(max_theta_idx) * 180/pi;
max_phi_deg = phi(max_phi_idx) * 180/pi;

% Calculate 3dB beamwidth (elevation)
half_power = max_gain / sqrt(2);
elevation_norm = AF_norm(phi_cut_idx, :);
above_half = elevation_norm >= half_power;
theta_3dB_indices = find(above_half);
if ~isempty(theta_3dB_indices)
    beamwidth_elevation = (theta_deg(theta_3dB_indices(end)) - theta_deg(theta_3dB_indices(1)));
else
    beamwidth_elevation = NaN;
end

% Calculate 3dB beamwidth (azimuth)
azimuth_norm = AF_norm(:, theta_cut_idx);
above_half_az = azimuth_norm >= half_power;
phi_3dB_indices = find(above_half_az);
if ~isempty(phi_3dB_indices)
    beamwidth_azimuth = (phi_deg(phi_3dB_indices(end)) - phi_deg(phi_3dB_indices(1)));
else
    beamwidth_azimuth = NaN;
end

% Display results
fprintf('\n=== Radiation Pattern Performance ===\n');
fprintf('Maximum gain direction:\n');
fprintf('  Theta = %.1f degrees\n', max_theta_deg);
fprintf('  Phi   = %.1f degrees\n', max_phi_deg);
fprintf('\nBeam pointing (target):\n');
fprintf('  Theta = %d degrees\n', theta_scan);
fprintf('  Phi   = %d degrees\n', phi_scan);
fprintf('\n3dB Beamwidth:\n');
fprintf('  Elevation: %.2f degrees\n', beamwidth_elevation);
fprintf('  Azimuth:   %.2f degrees\n', beamwidth_azimuth);
fprintf('\nArray Aperture:\n');
fprintf('  Circumference: %.2f wavelengths\n', 2*pi*R);
fprintf('  Height:        %.2f wavelengths\n', H);
fprintf('  Total area:    %.2f square wavelengths\n', 2*pi*R*H);
fprintf('\n========================================\n');

%% End of Program
fprintf('\nProgram completed successfully!\n');
