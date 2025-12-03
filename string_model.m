    clc, close all , clear all , format shortg
    
    % Add directories
    addpath('Functions FEM'); 
    
    %% Definition of the Infinite-dimensional PHS (String model)
    % Physical properties
    rho   = 1000;        % Densidad más normal (polímero/goma)
    E     = 1;         % Young's Modulus (tension)
    L     = 2;           % Largo
    I0    = 1e-4;        % Area de sección un poco más gruesa (radio ~5mm)
    
    % Infinite-dimensional model properties (Planar String)
    prop.dom = [0 L];
    prop.M = @(x) rho*I0*eye(2);
    prop.K = @(x) E*eye(2);
    prop.b = @(x) 0*ones(2,1);
    prop.F0 = zeros(2); 
    prop.F1 = eye(2);
    % Boundary conditions
    prop.Dirichlet = prop.dom;     % Coordinate where Dirichlet BC are applied
    prop.Neumann   = [];           % Coordinate where Neumann BC are applied
    prop.Didx = [1 1];             % Logical index relative to which generalized velocities are applied as control inputs.
    prop.Nidx = [];                % Logical index relative to which generalized tractions are applied as control inputs.
    
    %% Generate mesh 
    % Shape functions
    % 'C-D': Continuous-Discontinuous (continuous for displacement and discontinuous for stress and strains) 
    % 'C-C': All continuous  
    TAG = 'C-C';  
    
    FEM_order = 1;  %  Order of finite elements  (if TAG ='C-D' -> FEM_order = 1, othercase, FEM_order = max 10).
    Nelements = 20; %  Number of finite elements
    meshFEM = gMesh1D(prop,Nelements,FEM_order); meshFEM.TAG = TAG;
    
    %% Generate finite-dimensional model
    % Options:  
    % LM:   Standard FEM using Lagrange Multipliers to impose Dirichlet BC. (descriptor PH-DAE)
    % PM:   Standard FEM using the Penalty Method to impose Dirichlet BC.   (explicit PHS)
    % HR:   Mixed FEM using the Hellinger-Reissner-based approach.          (explicit PHS)
    % GHP:  Mixed FEM using the Generalized Hamilton's Principle.           (explicit PHS)
    % mLLM: Mixed FEM using the modified Linked Lagrange Multiplier method. (explicit PHS)
    
    prop.beta = 10;        % Link factor for mLLM method
    prop.beta_inf = 1e9;   % Penalty factor for penalty method (PM)
    
    [model] = FEM_PHS_1D(prop,meshFEM,'GHP');

