function [f,J] = nonlocal_facil_nonlocal_comp_solver(u,L1,L2,par,numPar,phase_cond)

% solve for stationary, periodic waves in the 1D nonlocal facilitaton and nonlocal competition model
% In scaled xi = ell*x/L coordinate (xi in [-ell,ell])
% Uses matrix methods 

rho = u(1:numPar.nx); % Solution/pattern to solve for.
omega = u(end); % Free parameter (placeholder wave speed)
L = numPar.L;   % Original grid is [-L,L]
%% Set up convolution kernels

xx = (numPar.Lx.*(0:numPar.nx-1)./numPar.nx - numPar.Lx/2)'; % x grid : [-Lx/2, Lx/2] with periodic boundaries - first point is -Lx/2, last point is Lx/2-dx
ell = numPar.Lx/2; % domain rescaling variable: new domain is [-ell, ell], which corresponds to [-Lx/2,Lx/2]

if (~isfield(par,'kernel'))  % If no kernel option supplied, default to Gaussian
    par.kernel = 'gaussian';
end

switch par.kernel

    case 'gaussian'
        gaus = @(x,sig,amp)amp.*exp(-x.^2./(2.*sig.^2));
        
       % gaussian for facilitation    
        G_a_norm_factor =  integral(@(x) gaus(x,ell*par.sd_a/numPar.L,numPar.L/(sqrt(2*pi)*par.sd_a*ell)),-numPar.Lx/2,numPar.Lx/2);
        G_a = gaus(xx,ell*par.sd_a/numPar.L,numPar.L/(sqrt(2*pi)*par.sd_a*ell))./G_a_norm_factor; % Vector representing the gaussian kernel. 
        % Max value is at index nx/2 + 1 - i.e., kernel is centered at gridpoint nx/2 + 1

        % gaussian for competition
        G_rc_norm_factor =  integral(@(x) gaus(x,ell*par.sd_rc/numPar.L,numPar.L/(sqrt(2*pi)*par.sd_rc*ell)),-numPar.Lx/2,numPar.Lx/2); 
        G_rc = gaus(xx,ell*par.sd_rc/numPar.L,numPar.L/(sqrt(2*pi)*par.sd_rc*ell))./G_rc_norm_factor; % Vector representing the gaussian kernel. 
        % Max value is at index nx/2 + 1 - i.e., kernel is centered at gridpoint nx/2 + 1

    case 'expo'  % exponential 
        expon = @(x,sig,amp) amp.*exp( -sqrt(2).*abs(x)./sig);

        % facilitation kernel
        G_a_norm_factor = integral(@(x) expon(x,ell*par.sd_a/numPar.L,numPar.L/(ell*sqrt(2)*par.sd_a)),-numPar.Lx/2,numPar.Lx/2);  
        G_a = expon(xx,ell*par.sd_a/numPar.L,numPar.L/(ell*sqrt(2)*par.sd_a))./G_a_norm_factor;
        
       % competition kernel
        G_rc_norm_factor = integral(@(x) expon(x,ell*par.sd_rc/numPar.L,numPar.L/(ell*sqrt(2)*par.sd_rc)),-numPar.Lx/2,numPar.Lx/2);  
        G_rc = expon(xx,ell*par.sd_rc/numPar.L,numPar.L/(ell*sqrt(2)*par.sd_rc))./G_rc_norm_factor;
        
    case 'tophat'  % Top hat kernel

        tophat = @(x,sig,amp) amp.*( sign(sqrt(3)*sig - numPar.L*x./ell) + sign(sqrt(3)*sig + numPar.L*x./ell) );

        % facilitation kernel
        G_a = tophat(xx,par.sd_a,numPar.L/(4*sqrt(3)*par.sd_a*ell));
        
        % competition kernel
        G_rc = tophat(xx,par.sd_rc,numPar.L/(4*sqrt(3)*par.sd_rc*ell));


    case 'algebraic'
        algebraic = @(x,sig) sig./( pi*sqrt(3) *(sig.^2/3 + x.^2));

        % facilitation kernel
        G_a_norm_factor = integral(@(x) algebraic(x,par.sd_a*ell/numPar.L),-numPar.Lx/2,numPar.Lx/2); 
        G_a = algebraic(xx,par.sd_a*ell/numPar.L)./G_a_norm_factor;
 

        % Competition kernel
        G_rc_norm_factor = integral(@(x) algebraic(x,par.sd_rc*ell/numPar.L),-numPar.Lx/2,numPar.Lx/2); 
        G_rc = algebraic(xx,par.sd_rc*ell/numPar.L)./G_rc_norm_factor;

     case 'smooth_hat' % smooth top hat kernel

        smooth_hat = @(x,sig,amp) amp.*( erf(sig*sqrt(3)-numPar.L*x/ell) + erf(sig*sqrt(3)+numPar.L*x/ell) );

         % facilitation kernel
         G_a_norm_factor = integral(@(x) smooth_hat(x,par.sd_a,numPar.L/(4*par.sd_a*sqrt(3)*ell)),-numPar.Lx/2,numPar.Lx/2); 
         G_a = smooth_hat(xx,par.sd_a,numPar.L/(4*par.sd_a*sqrt(3)*ell))./G_a_norm_factor;
        
        % Competition kernel
        G_rc_norm_factor = integral(@(x) smooth_hat(x,par.sd_rc,numPar.L/(4*par.sd_rc*sqrt(3)*ell)),-numPar.Lx/2,numPar.Lx/2); 
        G_rc = smooth_hat(xx,par.sd_rc,numPar.L/(4*par.sd_rc*sqrt(3)*ell))./G_rc_norm_factor;
        
end

% Create convolution matrices:

% Matrix for facilitation (altruism) convolution
Ma = zeros(numPar.nx,numPar.nx);
Ma(numPar.nx/2+1,:) = G_a;
% first half of shifted matrix
for k = 1:numPar.nx/2
    Ma(k,:) = circshift(G_a,k-numPar.nx/2-1);
end
% Second half of shifted matrix
for k = 1:numPar.nx/2-1
    Ma(numPar.nx/2+1+k,:) = circshift(G_a,k);
end
Ma = numPar.dx*Ma;

% Matrix for competition convolution
Mrc = zeros(numPar.nx,numPar.nx);
Mrc(numPar.nx/2+1,:) = G_rc;
% first half of shifted matrix
for k = 1:numPar.nx/2
    Mrc(k,:) = circshift(G_rc,k-numPar.nx/2-1);
end
% Second half of shifted matrix
for k = 1:numPar.nx/2-1
    Mrc(numPar.nx/2+1+k,:) = circshift(G_rc,k);
end
Mrc = numPar.dx*Mrc;


%% Non-local nonlinear reaction term

MaRho = Ma*rho;
MrcRho = Mrc*rho;
denom = par.b_max./par.b0 + par.phi.*MaRho;
cc_term = (1 - MrcRho./par.K);

% nonlinear term
nonlin_term = par.g0.*rho.*(1-par.c.*par.phi + par.b_max.*par.phi.*MaRho./denom).*cc_term-par.d.*rho;


%% steady state equation for rho
L1 = ell.*L1./L;
L2 = (ell^2).*L2./(L^2);
line1 = par.kD.*L2*rho + omega*L1*rho + nonlin_term; 


% Phase condition (standard traveling wave condition)
u_phase_th = L1*phase_cond.u_old(1:numPar.nx); % Derivative of phase condition
line2 = (u_phase_th)'*(rho - phase_cond.u_old); % phase condition (standard traveling wave condition)

f = [line1; line2]; % Full equation to solve. 

if nargout > 1
% Jacobian
  
    % Components of the nonlinear term
    term1 = -par.d + par.g0.*( 1 - par.c*par.phi + par.b_max.*par.phi.*MaRho./denom).*cc_term;
    term1 = spdiags(term1,0,numPar.nx,numPar.nx);
        

    term2 = par.g0.*rho.*(1./denom.^2).*((par.b_max^2*par.phi)./(par.b0)).*cc_term;
    term2 = spdiags(term2,0,numPar.nx,numPar.nx)*Ma ; 

    term3 = -par.g0.*rho.*(1 - par.c.*par.phi + par.b_max.*par.phi.*MaRho./denom)./par.K;
    term3 = spdiags(term3,0,numPar.nx,numPar.nx)*Mrc;

    % Full nonlinear term
    nonlin_jacob = term1 + term2 + term3;


    drho = [par.kD.*L2 + omega*L1 + nonlin_jacob; % dline1/drho
         (u_phase_th)']; % dline2/drho
 
    dL = [L1*rho;0];


    J = [drho,dL];
    J = sparse(J);

end


