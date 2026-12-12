function f = uniform_soln(rho,par)
% function for uniform states in the nonlocal competition and nonlocal
% facilitation model
% includes zero state


f = par.g0.*rho.*(1-par.c.*par.phi + (par.b_max.*par.phi.*rho)./(par.b_max./par.b0 + par.phi.*rho)).*(1-rho./par.K) -par.d.*rho;
