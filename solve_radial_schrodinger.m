graphics_toolkit('gnuplot'); % If available, 'qt' gives even sharper interactive windows
clear all; close all; clc;

% --- 1. ATOM & QUANTUM NUMBER SELECTION ---
Z = 21;                  % Atomic number (e.g., 1 for H, 3 for Li, 5 for B, 21 for Sc)
override_quantum = false; % Set to 'true' to manually set n, l, m below
manual_n = 3;
manual_l = 2;
manual_m = 2;            % Magnetic quantum number: -l <= m <= l

fprintf('Simulating Z=%d...\n', Z);

% --- 2. ELECTRON CONFIGURATION ---
orbitals = {1, 0, 2, '1s'; ...
            2, 0, 2, '2s'; ...
            2, 1, 6, '2p'; ...
            3, 0, 2, '3s'; ...
            3, 1, 6, '3p'; ...
            4, 0, 2, '4s'; ...
            3, 2, 10, '3d'};

if override_quantum
    n_active = manual_n;
    l_active = manual_l;
    m_active = manual_m;
    subshells = {'s', 'p', 'd', 'f'};
    orbital_name = [num2str(n_active), subshells{l_active + 1}, ' (m=', num2str(m_active), ')'];
else
    remaining = Z;
    n_active = 1; l_active = 0; m_active = 0; orbital_name = '1s';
    for i = 1:size(orbitals, 1)
        cap = orbitals{i, 3};
        if remaining <= cap
            n_active = orbitals{i, 1};
            l_active = orbitals{i, 2};
            orbital_name = orbitals{i, 4};
            % Default m choice to show distinct lobes (e.g., m=1 for p, m=2 for d)
            m_active = l_active;
            break;
        else
            remaining = remaining - cap;
        end
    end
end

% --- 3. DYNAMIC RADIAL GRID & SCHRODINGER SOLVER ---
r_scale = (n_active^2) / Z;
r_max = max(15, r_scale * 12);
N = 1200;

% Start grid at a clean step 'dr' to prevent numerical 0/0 spikes in u(r)/r
r = linspace(r_max/N, r_max, N)';
dr = r(2) - r(1);
e = ones(N, 1);

T = -0.5 * (diag(-2*e) + diag(e(1:N-1), 1) + diag(e(1:N-1), -1)) / dr^2;
V_eff = -Z./r + (l_active*(l_active+1))./(2*r.^2);
H = T + diag(V_eff);

[V_vec, E_val] = eig(H);
[~, idx] = sort(diag(E_val));

level = n_active - l_active;
u_n = V_vec(:, idx(level));
u_n = u_n / sqrt(trapz(r, u_n.^2));

% Convert u(r) to R(r) = u(r)/r and extrapolate smoothly to r = 0
R_n = u_n ./ r;
r = [0; r];
R_n = [2*R_n(1) - R_n(2); R_n]; % Smooth linear extrapolation at the origin (r=0)

% --- 4. 2D VISUALIZATION & ANGULAR HARMONICS (l, m) ---
% Automatically zoom the camera to fit the orbital's physical radius!
grid_lim = r_scale * 4.5;
res = 800;
[X, Y] = meshgrid(linspace(-grid_lim, grid_lim, res));
R = sqrt(X.^2 + Y.^2);
Theta = atan2(Y, X); % Angle in XY plane (or XZ plane depending on orbital)

Psi_R = interp1(r, R_n, R, 'pchip', 0);

% Real Spherical Harmonics cross-sections based on (l, m)
if l_active == 0
    Angular = 1; % s-orbital
elseif l_active == 1
    if m_active == 0
        Angular = cos(Theta); % pz (in XZ plane)
    elseif m_active == 1
        Angular = cos(Theta); % px (in XY plane)
    else
        Angular = sin(Theta); % py (in XY plane)
    end
elseif l_active == 2
    if m_active == 0
        Angular = 3*cos(Theta).^2 - 1; % dz^2 (in XZ plane - dumbbell + ring!)
    elseif abs(m_active) == 1
        Angular = sin(Theta).*cos(Theta); % dxz / dyz
    else
        Angular = sin(2*Theta); % dxy (4-leaf clover)
    end
else
    Angular = 1;
end

Prob = (Psi_R .* Angular).^2;

% Apply gamma correction (Prob.^0.4) so faint outer lobes become vividly visible
Prob_vis = Prob .^ 0.4;

% --- 5. PLOTTING THE OUTPUT ---
h_fig = figure(1, 'Position', [100, 100, 800, 700]);
imagesc([-grid_lim grid_lim], [-grid_lim grid_lim], Prob_vis);
set(gca, 'YDir', 'normal');
colormap(hot);
axis equal tight;
colorbar;

title(['Atom Z = ', num2str(Z), ' | Orbital: ', orbital_name], 'FontSize', 14, 'FontWeight', 'bold');
xlabel('x (a.u.)', 'FontSize', 12);
ylabel('y (a.u.)', 'FontSize', 12);
set(gca, 'FontSize', 11);
% Clip extreme central spike so s-orbitals (Z=1, Z=2) render with full radius
max_val = prctile(Prob_vis(:), 99.5);
if max_val > 0
    caxis([0, max_val]);
end
drawnow;
