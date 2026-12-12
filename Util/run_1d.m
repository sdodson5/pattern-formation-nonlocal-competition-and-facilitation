function p = run_altruism_1d(par,numPar,Tfinal,p)

%% Set up
dt = numPar.dt;

if (~isfield(par,'kernel'))  % If no kernel option supplied, default to Gaussian
    par.kernel = 'gaussian';
end

if (~exist('p','var'))
    % initial population
    p0 = ones(numPar.nx,1) + rand([numPar.nx,1]);
    p = p0;
end

[~,L2] = ComputeLinearOperator_1D(numPar); % Diffusion matrix

xx = (numPar.Lx.*(0:numPar.nx-1)./numPar.nx - numPar.Lx/2)'; % x grid : [-Lx/2, Lx/2] with periodic boundaries
ell = numPar.Lx/2; % domain re-scaling variable: new domain is [-ell, ell], which corresponds to [-Lx/2,Lx/2]
     
%% Define convolution kernel
switch par.kernel

    case 'gaussian'  % Gaussian kernel (default)
        gaus = @(x,sig,amp)amp.*exp(-(x).^2./(2.*sig.^2));

        
        % gaussian for altruism
        G_a_norm_factor =  integral(@(x) gaus(x,ell*par.sd_a/numPar.L,numPar.L/(sqrt(2*pi)*par.sd_a*ell)),-ell,ell);
        G_a = gaus(xx,ell*par.sd_a/numPar.L,numPar.L/(sqrt(2*pi)*par.sd_a*ell))./G_a_norm_factor; 
        f_a = fft(G_a);
        
        % gaussian for competition
        G_rc_norm_factor =  integral(@(x) gaus(x,ell*par.sd_rc/numPar.L,numPar.L/(sqrt(2*pi)*par.sd_rc*ell)),-ell,ell);  
        G_rc=gaus(xx,ell*par.sd_rc/numPar.L,numPar.L/(sqrt(2*pi)*par.sd_rc*ell))./G_rc_norm_factor; 
        f_rc = fft(G_rc);

    case 'expo' % exponential kernel 

        expon = @(x,sig,amp) amp.*exp( -sqrt(2).*abs(x)./sig);

        % altruism kernel
        G_a_norm_factor = integral(@(x) expon(x,ell*par.sd_a/numPar.L,numPar.L/(ell*sqrt(2)*par.sd_a)),-numPar.Lx/2,numPar.Lx/2);  
        G_a = expon(xx,ell*par.sd_a/numPar.L,numPar.L/(ell*sqrt(2)*par.sd_a))./G_a_norm_factor;
        f_a = fft(G_a);

        % competition kernel
        G_rc_norm_factor = integral(@(x) expon(x,ell*par.sd_rc/numPar.L,numPar.L/(ell*sqrt(2)*par.sd_rc)),-numPar.Lx/2,numPar.Lx/2);  
        G_rc = expon(xx,ell*par.sd_rc/numPar.L,numPar.L/(ell*sqrt(2)*par.sd_rc))./G_rc_norm_factor;
        f_rc = fft(G_rc);

    case 'tophat'  % Top hat kernel 

        tophat = @(x,sig,amp) amp.*( sign(sqrt(3)*sig - numPar.L*x./ell) + sign(sqrt(3)*sig + numPar.L*x./ell) );

        % altruism kernel
        G_a = tophat(xx,par.sd_a,numPar.L/(4*sqrt(3)*par.sd_a*ell));
        f_a = fft(G_a);

        % competition kernel
        G_rc = tophat(xx,par.sd_rc,numPar.L/(4*sqrt(3)*par.sd_rc*ell));
        f_rc = fft(G_rc);


    case 'algebraic' % Algebraic kernel

        algebraic = @(x,sig) sig./( pi*sqrt(3) *(sig.^2/3 + x.^2));

        % altruism kernel
        G_a = algebraic(xx,par.sd_a*ell/numPar.L);
        f_a = fft(G_a);

        % Competition kernel
        G_rc = algebraic(xx,par.sd_rc*ell/numPar.L);
        f_rc = fft(G_rc);

    case 'smooth_hat' % smooth top hat kernel

        smooth_hat = @(x,sig,amp) amp.*( erf(sig*sqrt(3)-numPar.L*x/ell) + erf(sig*sqrt(3)+numPar.L*x/ell) );

         % altruism kernel
        G_a = smooth_hat(xx,par.sd_a,numPar.L/(4*par.sd_a*sqrt(3)*ell));
        f_a = fft(G_a);

        % Competition kernel
        G_rc = smooth_hat(xx,par.sd_rc,numPar.L/(4*par.sd_rc*sqrt(3)*ell));
        f_rc = fft(G_rc);

end

% convolution
myconv =@(v1,f2) numPar.dx.*real(fftshift( ifft(fft(v1).*f2)) ); % Assumes f2 is already in FFT form (saves time because don't need to recompute the FFT of the Guassian kernels)

%% Time evolution

% vector field: nonlocal competition and nonlocal facilitation
f = @(p) par.g0.*p.*(1-par.c.*par.phi + (par.b_max.*par.phi.*myconv(p,f_a))./(par.b_max./par.b0 + par.phi.*myconv(p,f_a))).*(1-myconv(p,f_rc)./par.K)...
    -par.d.*p;

% Implicit Block matrix for Crank-Nicholson time evolution
L2 = (ell^2*par.kD/numPar.L^2).*L2; % Scale Laplacian
Dp = speye(numPar.nx,numPar.nx)-(dt/2)*L2;


for k = 1
      % Crank-Nicholson & Euler for first time step (to get history)
      fp = f(p);
      p = Dp \ (p + (dt/2)*L2*p + dt*fp );
end 

fp_minus = fp;

for k = 2:Tfinal

      fp = f(p);
      p = Dp \ (p + (dt/2)*L2*p  + 3*dt*fp./2 - dt*fp_minus./2); % CN-AB method

      % Prepare for next time step
      fp_minus = fp;

end 










