Matlab code to simulate patterns in a 1D reaction-diffusion PDE with nonlocal competition and nonlocal facilitation terms. 

Companion code with the manuscript: Clifton, O., Dodson, S., & Cooney, D. B. (2026). Kernel-dependent pattern formation in a population model with nonlocal facilitation and competition. arXiv preprint arXiv:2608.23964.
https://arxiv.org/abs/2608.23964.

Main files are:
1. simulate_1D_nonlocal_comp_nonlocal_facil: Uses Crank-Nicolson/Adams-Bashforth + FFT methods to simulate the 1D PDE in time using random perturbations from a uniform state. Creates an initial guess for the continuation solver code

2. continue_1D_patterns: Secant continuation of the 1D pattern in a parameter value.

Helper files are in `Util` Folder. Initial condition files and continuation files stored in `files`.   
