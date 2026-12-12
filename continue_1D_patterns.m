% 1D continuation code
% Uses matrix methods - no FFT

close all; clear;

%% Input
file_names.initial_cond = 'files/gaussian_initial_condition.mat';   % starting solution/guess
file_names.out_file = 'files/continuation_plus.mat';     % out file name

file_names.problem = 'nonlocal_facil_nonlocal_comp_solver';          % System that is being solved
file_names.uniform = 'uniform_soln';                         % Uniform solution: Only needed if ss_soln_flag = 1

% Continuation parameters
contPar.final = 8;
contPar.ds = 20;                % continuation step size: should always be positive!
contPar.initial_ds = +0.001;      % initial step: sign determines direction of continuation
contPar.Name = 'd';             % Continuation parameter
contPar.Free = 'omega';         % Free parameter (domain length)
contPar.numContSteps = 2000;     % Maximum number of continuation steps

% Flags
stability_check = 1;   % Turn on/off linear stability check 
eval_threshold = 1e-8; % Threshold for determining unstable eigenvalue 
ss_soln_flag = 0; % Turn on/off computation of non-trivial ss pattern 
neg_pattern = 0;  % Stop if pattern becomes negative in the continuation.

% Additional paths
addpath Util/

%% Set up

u0 = load(file_names.initial_cond);
numPar = u0.numPar;
par = u0.par; 
rho0 = u0.rho(1:numPar.nx);

% Set additional parameter values
par.omega = 0; % wave speed/frequency

% Additional variables
fh = str2func(file_names.problem); % problem to be solved
xx = (numPar.Lx.*(0:numPar.nx-1)./numPar.nx - numPar.Lx/2)'; % domain

[L1, L2] = ComputeLinearOperator_1D(numPar); % compute first and second derivative matrices

options = optimset('Display','iter','Jacobian','on', 'TolX',1.e-6,'TolFun',1.e-6,'MaxIter',100); % fsolve options

% Define vectors to store continuation parameters and properties of the pattern
cont_vec = zeros(1,contPar.numContSteps+2);
free_vec = zeros(1,contPar.numContSteps+2);
free_vec(1) = par.(contPar.Free);
cont_vec(1) = par.(contPar.Name);


%% Initialize secant continuation: Get first two points

% Solve to ensure input data is a solution
U0 = [rho0; par.(contPar.Free)];
phase_cond.u_old = rho0;  % phase condition

uout = fsolve(@(y) fh(y,L1,L2,par,numPar,phase_cond),U0,options);  
par.(contPar.Free) = uout(end);

sol0 = [uout; par.(contPar.Name)]; % First solution point.
phase_cond.u_old = uout(1:numPar.nx); % Set new phase condition

% Store information
amplitude = zeros(1, contPar.numContSteps+2); % Track amplitude of the pattern 
amplitude(1) = mean(findpeaks(uout(1:numPar.nx)))- mean(uout(1:numPar.nx));

max_min_value = zeros(2,contPar.numContSteps+2); % Track the max and minimum value of the pattern
max_min_value(:,1) = [min(uout(1:numPar.nx)); max(uout(1:numPar.nx))];

mass = zeros(1, contPar.numContSteps+2);  % Track the energy/mass of the pattern (integral)
mass(1) = trapz([xx; 1],[uout(1:numPar.nx);uout(1)]);

% ss soln
if ss_soln_flag
    % Compute the nontrivial ss soln - just a scalar solve
    f_scalar = str2func(file_names.uniform);
    ss_soln_vals = zeros(contPar.numContSteps+2,1); 
    ic0 = 90;

    tmp1 = fsolve(@(y) f_scalar(y,par), ic0);
    ss_soln_vals(1) = tmp1;

end

if stability_check
        unstable_vals = cell(contPar.numContSteps+2,1); % define a cell structure to store unstable eigenvalues
        unstable_indicator = zeros(1,contPar.numContSteps+2); % number of unstable eigenvalues detected.

        [~,J] = fh(uout,L1,L2,par,numPar,phase_cond);  
        J = J(1:numPar.nx,1:numPar.nx); % Remove phase condition
        vals = eig(full(J));
        tmp = real(vals);
        unstable_vals{1} = vals(tmp>eval_threshold);
        unstable_indicator(1) = nnz(unstable_vals{1});
end

% Second point
par.(contPar.Name) = par.(contPar.Name) + contPar.initial_ds; % Update continuation parameter

uout  = fsolve(@(y) fh(y,L1,L2,par,numPar,phase_cond),uout,options); 
par.(contPar.Free) = uout(end);
sol1 = [uout; par.(contPar.Name)]; % Second point
phase_cond.u_old = uout(1:numPar.nx); % reset phase condition

free_vec(2) = par.(contPar.Free);
cont_vec(2) = par.(contPar.Name);
amplitude(2) = mean(findpeaks(uout(1:numPar.nx)))- mean(uout(1:numPar.nx));
mass(2) = trapz([xx; 1],[uout(1:numPar.nx);uout(1)]); % Trapezoidal integration of the pattern in space
max_min_value(:,2) = [min(uout(1:numPar.nx)); max(uout(1:numPar.nx))];

if stability_check
        [~,J] = fh(uout,L1,L2,par,numPar,phase_cond);  
        J = J(1:numPar.nx,1:numPar.nx); % Remove phase condition
        vals = eig(full(J));
        tmp = real(vals);
        unstable_vals{2} = vals(tmp>eval_threshold);
        unstable_indicator(2) = nnz(unstable_vals{2});
end

% ss soln
if ss_soln_flag
    % Compute the nontrivial ss soln - just a scalar solve
    tmp1 = fsolve(@(y) f_scalar(y,par), ss_soln_vals(1));
    ss_soln_vals(2) = tmp1;

end


for k = 1:contPar.numContSteps
    disp(k)
    disp([contPar.Name ': ' num2str(par.(contPar.Name))])
    
    % Predictor
    pred = sol1 + (sol1 - sol0)/norm(sol1 - sol0, 2) * contPar.ds;
    
    uout  = fsolve(@(sol) FixedPointSecantPredictorCorrector_1D_general(sol,sol1,sol0,par,numPar,L1,L2,contPar,phase_cond,fh),pred,options);
    par.(contPar.Free) = uout(end-1);
    par.(contPar.Name) = uout(end);
    
    phase_cond.u_old = uout(1:numPar.nx);

    cont_vec(k+2) = par.(contPar.Name);
    free_vec(k+2) = par.(contPar.Free);
    amplitude(k+2) = mean(findpeaks(uout(1:numPar.nx))) - mean(uout(1:numPar.nx)); 
    mass(k+2) = trapz([xx; 1],[uout(1:numPar.nx); uout(1)]);
    max_min_value(:,k+2) = [min(uout(1:numPar.nx)); max(uout(1:numPar.nx))];

    if stability_check
        [~,J] = fh(uout(1:numPar.nx+1),L1,L2,par,numPar,phase_cond);  
        J = J(1:numPar.nx,1:numPar.nx); % Remove phase condition
        vals = eig(full(J));
        tmp = real(vals);
        unstable_vals{k+2} = vals(tmp>eval_threshold);
        unstable_indicator(k+2) = nnz(unstable_vals{k+2});
    end

    % ss soln
    if ss_soln_flag
        % Compute the nontrivial ss soln - just a scalar solve
    
        tmp1 = fsolve(@(y) f_scalar(y,par), ss_soln_vals(k+1));
        ss_soln_vals(k+2) = tmp1;
    
    end
    
    if mod(k,20) == 0 % increase the mod number if want plots less often. 
 
        % Contination diagram: continuation parameter versus wave speed
        % (wave speed should be 0, or nearly 0)
        figure(1); plot(cont_vec(1:k+2),free_vec(1:k+2),'-o','linewidth',2); title('Continuation Diagram','FontSize',16);
        ylabel(contPar.Free); xlabel(contPar.Name); set(gca,'fontsize',20,'linewidth',2); drawnow;
        
        % plot solutions
        figure(2); hold on; plot(xx,uout(1:numPar.nx),'linewidth',2); xlabel('x'); ylabel('U'); hold off; 
        set(gca,'fontsize',20,'linewidth',2)

        if stability_check 
            % continuation parameter versus max value. Stability indicated
            unstable_idx = find(unstable_indicator(1:k+2)); 
            stable_idx = find(unstable_indicator(1:k+2)==0);
            figure(3); hold on;
            plot(cont_vec(stable_idx),max_min_value(2,stable_idx),'k.','MarkerSize',20);
            plot(cont_vec(unstable_idx),max_min_value(2,unstable_idx),'b.','MarkerSize',20);
            ylabel('Max value'); xlabel(contPar.Name);
            set(gca,'fontsize',20,'linewidth',2); hold off;
            drawnow;  
    
        else
            % continuation parameter versus pattern max value. Stability not marked
            figure(3); plot(cont_vec(1:k+2),max_min_value(2,1:k+2),'o-','linewidth',2); 
            ylabel('Amplitude'); xlabel(contPar.Name);
            set(gca,'fontsize',20,'linewidth',2); 
            drawnow;  
        
        end
       
    end
    
% conditions to stop the continuation based on continuation parameter value
% and direction of continuation
if  (sign(contPar.initial_ds) < 0) && (par.(contPar.Name) < contPar.final)
        disp(['Final Value reached: ' num2str(par.(contPar.Name))]);
        break;
        
    elseif (sign(contPar.initial_ds) > 0) && (par.(contPar.Name) > contPar.final)
        disp(['Final Value reached: ' num2str(par.(contPar.Name))]);
        break;
end

if min(uout(1:numPar.nx))<-(1e-4) % Stop if any part of the pattern becomes negative.
    disp('Pattern Negative');
    neg_pattern = 1;
    break;
end
    
    % Prepare for next step
    sol0 = sol1; 
    sol1 = uout; 
    
end

if (k < contPar.numContSteps)&& (neg_pattern ==0)
    % Set continuation parameter to exact value and do a final fsolve (if final parameter reached)
    par.(contPar.Name) = contPar.final;
    uout = fsolve(@(y) fh(y,L1,L2,par,numPar,phase_cond),uout(1:end-1),options);  
    par.(contPar.Free) = uout(end);

else

    disp(['Continuation steps completed before final value reached. Final value: ' num2str(par.(contPar.Name))]);
    
end

% Remove extra zero elements from vectors
N = nnz(cont_vec)-1;
cont_vec = cont_vec(1:N);
free_vec = free_vec(1:N);
amplitude = amplitude(1:N);
mass = mass(1:N);
max_min_value = max_min_value(:,1:N);

rho = uout(1:numPar.nx);

%% Make final plots of all tracked variables

% plot solutions
figure(2); hold on; plot(xx,uout(1:numPar.nx),'linewidth',2); xlabel('x'); ylabel('U'); hold off; 
set(gca,'fontsize',20,'linewidth',2)

% Pattern amplitude. 
figure(3); plot(cont_vec,amplitude,'o-','linewidth',2); 
ylabel('Amplitude'); xlabel(contPar.Name);
set(gca,'fontsize',20,'linewidth',2); 
drawnow;

% Min and max value of patterns
figure; hold on;
plot(cont_vec,max_min_value(1,:),'o-','linewidth',2);
plot(cont_vec,max_min_value(2,:),'o-','linewidth',2);
set(gca,'fontsize',20,'linewidth',2);
xlabel(contPar.Name); ylabel('Minimum and maximum solution values');
legend('min(\rho)','max(\rho)')


% Save files   
if stability_check
    unstable_vals = unstable_vals(1:N);
    unstable_indicator = unstable_indicator(1:N);

    unstable_idx = find(unstable_indicator); 
    stable_idx = find(unstable_indicator==0);
    figure(3); hold on;
    plot(cont_vec(stable_idx),amplitude(stable_idx),'k.','MarkerSize',20);
    plot(cont_vec(unstable_idx),amplitude(unstable_idx),'b.','MarkerSize',20);
    ylabel('Amplitude'); xlabel(contPar.Name);
    set(gca,'fontsize',20,'linewidth',2); hold off;
    drawnow;  


   save(file_names.out_file,'par','numPar','rho','cont_vec','free_vec','amplitude','unstable_vals','mass','max_min_value','unstable_indicator');
else

    save(file_names.out_file,'par','numPar','rho','cont_vec','free_vec','amplitude','mass','max_min_value');
end


