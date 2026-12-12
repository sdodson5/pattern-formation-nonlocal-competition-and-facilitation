
% Simulate the 1D nonlocal competition and nonlocal facilitation model on a periodic domain
% Random initial data.

close all; clear;

outfile = 'files/gaussian_initial_condition.mat'; % add file path to save output data
addpath Util/

% set grid sizes and mesh sizes
numPar.L = 50;      % Physical grid size - original domain size is [-L,L]
numPar.Lx = 2;      % scaled domain size - grid ends up being [-Lx/2,Lx/2]
numPar.nx = 1024;   % Number of grid points
numPar.dx = numPar.Lx/numPar.nx; % Grid spacing
numPar.xgrid = 'FD'; % centered finite difference
numPar.order = '4';  % 4th order

% Set default parameter values
default_1d_params;

par.kernel = 'gaussian'; % 'gaussin' (default),' expo', 'tophat', 'algebraic'

Tfinal = 10000; % Number of time-steps - run for a long time to get to a steady state
numPar.dt = 0.05; % Time step


% Additional variables: set up solving for the uniform state
options = optimset('Display','iter','TolX',1.e-6,'TolFun',1.e-6,'MaxIter',100); 
file_names.uniform = 'uniform_soln';
f_scalar = str2func(file_names.uniform);


%% Simulate
% Initial condition
xx = (numPar.Lx.*(0:numPar.nx-1)./numPar.nx -numPar.Lx/2 )'; % x grid : [-Lx/2, Lx/2] with periodic boundaries

tmp = fsolve(@(y) f_scalar(y,par), 90, options); % Solves for the uniform state given current parameter values (may need to edit if a positive uniform state does not exist)
p0 = tmp*ones(numPar.nx,1) + rand([numPar.nx,1]);  % add random perturbations
p0(p0<0) = 0; % Ensure initial condition starts positive

% Run simulation
p = run_1d(par,numPar,Tfinal,p0);

figure; plot(xx,p,'linewidth',3);
xlabel('x'); ylabel('\rho');
set(gca,'fontsize',20,'linewidth',2)


if ~isempty(outfile)

    rho = p;
    save(outfile,'rho','numPar','par');

end




