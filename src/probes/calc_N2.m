
function N2 = calc_N2(z, rho)
%CALC_N2: Calculate N2 buoyancy frequency from lab probe measurements
% Inputs: 
%   - z : Depths
%   - rho: densities

% Initial plot of density
subplot(1, 2, 1)
plot(rho, z, '.k');

% Sort & smooth (aggressively)
%[z, zind] = unique(z, 'sorted');
%rho = rho(zind);
rho = smooth(z, rho, 0.10, 'rloess');

% Plot smoothed density profile
hold on
plot(rho, z, '-k');

% Calculate derivatives using the FiniteDiff tool (in SPINSmatlab)
Dmat = FiniteDiff(z, 1, 2, false, false);
drho_dz = Dmat*rho;
N2 = (-9.81/1026)*drho_dz;

% Plot the N2
subplot(1, 2, 2);
plot((N2), z);

fprintf('Max N^2 = %2.2f s^-2 \n', max(N2))
