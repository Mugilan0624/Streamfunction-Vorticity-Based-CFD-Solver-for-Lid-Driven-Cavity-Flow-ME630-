% Lid-Driven Cavity Flow with Original Boundary Conditions
clear;
clc;

% Parameters
L = 1.0;             % Length of the cavity
Nx = 257;            % Number of grid points in x-direction
Ny = 257;            % Number of grid points in y-direction
dx = L / (Nx - 1);   % Grid spacing in x
dy = L / (Ny - 1);   % Grid spacing in y
Re = 3200;            % Reynolds number
dt = 0.001;          % Time step
max_iterations = 50000; % Number of iterations
tol = 1e-6;          % Convergence tolerance

% Initialize variables
x = linspace(0, L, Nx);
y = linspace(0, L, Ny);
[xx, yy] = meshgrid(x, y);

psi = zeros(Nx, Ny);             % Stream function
omega = zeros(Nx, Ny);           % Vorticity
u = zeros(Nx, Ny);               % x-velocity
v = zeros(Nx, Ny);               % y-velocity

% Boundary condition for u-velocity at the top lid
u(:, Ny) = 1.0;

% Time-stepping loop
iteration = 0;
convergence_time = 0;
while iteration < max_iterations
    iteration = iteration + 1;
    
    % Step 1: Perform Jacobi iteration for stream function (psi)
    psi_old = psi;
    while true
        % Apply boundary conditions for psi (stream function)
        psi(:, 1) = 0;          % Left boundary
        psi(:, Ny) = 0;         % Right boundary
        psi(1, :) = 0;          % Bottom boundary
        psi(Nx, :) = 0;         % Top boundary
        
        % Jacobi iteration for stream function
        for i = 2:Nx-1
            for j = 2:Ny-1
                psi(i, j) = 0.25 * (psi(i+1, j) + psi(i-1, j) + psi(i, j+1) + psi(i, j-1) - dx^2 * omega(i, j));
            end
        end
        
        % Check for convergence
        if max(max(abs(psi - psi_old))) < tol
            convergence_time = iteration * dt; % Calculate convergence time
            break;
        end
        psi_old = psi;
    end
    
    % Step 2: Reapply boundary conditions for vorticity (omega) using the updated psi
    omega(1, :) = (16 * psi(2, :) / dx^2) - omega(2, :);                    % Left wall
    omega(Nx, :) = (16 * psi(Nx-1, :) / dx^2) - omega(Nx-1, :);             % Right wall
    omega(:, 1) = (16 * psi(:, 2) / dy^2) - omega(:, 2);                    % Bottom wall
    omega(:, Ny) = (16 * psi(:, Ny-1) / dy^2) + (8 / dy) - omega(:, Ny-1);  % Top wall

    % Step 3: Solve for vorticity (omega) using the updated stream function
    omega_old = omega;
    for i = 2:Nx-1
        for j = 2:Ny-1
            convection_term = - ((psi(i, j+1) - psi(i, j-1)) * (omega(i+1, j) - omega(i-1, j)) - ...
                                (psi(i+1, j) - psi(i-1, j)) * (omega(i, j+1) - omega(i, j-1))) / (4 * dx * dy);
            diffusion_term = (omega(i+1, j) + omega(i-1, j) + omega(i, j+1) + omega(i, j-1) - 4 * omega(i, j)) / (Re * dx^2);
            omega(i, j) = omega(i, j) + dt * (convection_term + diffusion_term);
        end
    end

    % Step 4: Reapply boundary conditions for vorticity after solving
    omega(1, :) = (16 * psi(2, :) / dx^2) - omega(2, :);                    % Left wall
    omega(Nx, :) = (16 * psi(Nx-1, :) / dx^2) - omega(Nx-1, :);             % Right wall
    omega(:, 1) = (16 * psi(:, 2) / dy^2) - omega(:, 2);                    % Bottom wall
    omega(:, Ny) = (16 * psi(:, Ny-1) / dy^2) + (8 / dy) - omega(:, Ny-1);  % Top wall

    % Step 5: Calculate velocity components (u and v) from updated stream function
    for i = 2:Nx-1
        for j = 2:Ny-1
            u(i, j) = (psi(i, j+1) - psi(i, j-1)) / (2 * dy);  % u = d(psi)/dy
            v(i, j) = -(psi(i+1, j) - psi(i-1, j)) / (2 * dx); % v = -d(psi)/dx
        end
    end
end

% Visualization using streamslice
figure;
streamslice(xx, yy, u', v', 2, 'k'); % Use streamslice to display velocity field
hold on;
contour(xx, yy, psi', linspace(min(psi(:)), max(psi(:)), 12), 'b'); % Overlay streamlines for clarity
axis equal;
title(['Streamline and Velocity Field for Re = ', num2str(Re), ...
       ' (Time = ', num2str(convergence_time, '%.2f'), ' s)']);
xlabel('x');
ylabel('y');
grid on;

% Step 7: Plot comparison of u and v at x = 0.5 for all values of y
y_index = round(Ny / 2); % Index corresponding to x = 0.5, assuming L = 1.0 and Nx = Ny

% Plot u velocity at x = 0.5 (mid-point)
figure;
subplot(2, 1, 1);
plot(y, u(y_index, :), 'r', 'LineWidth', 2);
title('u-velocity at x = 0.5');
xlabel('y');
ylabel('u');

% Plot v velocity at x = 0.5 (mid-point)
subplot(2, 1, 2);
plot(y, v(y_index, :), 'b', 'LineWidth', 2);
title('v-velocity at x = 0.5');
xlabel('y');
ylabel('v');
grid on;
