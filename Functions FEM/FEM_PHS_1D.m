function model = FEM_PHS_1D(prop,meshFEM,FEM_method)
%
% prop      :   Properties of the PDE: 2D Linear PHS with diff operator of order 1.
% meshFEM   :   Properties of the mesh.
% FEM_method:   Method used to discretize the PDE: 'LM', 'PM', 'HR', 'GHP', 'mLLM'

%% Factors
beta = prop.beta;
beta_inf = prop.beta_inf;

%% Dimensions 
n_PDE = size(prop.F0,2);    m_PDE = size(prop.F0,1);
NN = length(meshFEM.coor);  NE = meshFEM.NE;

N_Omega = n_PDE*NN;  TAG = meshFEM.TAG;       
if     isequal(TAG,'C-D'); M_Omega = m_PDE*NE; 
elseif isequal(TAG,'C-C'); M_Omega = m_PDE*NN; 
end

%% Boundary conditions
if strcmp(FEM_method,'mLLM')
    % Definition of the Dirichlet Domain
    NND = []; M_OmegaD = []; prop.elements_Domain_D = []; Nodes_DB = []; Nodes_DD = [];
    if not(isempty(prop.Dirichlet))
      for i=1:length(prop.Dirichlet); Nodes_DB(i) = find(meshFEM.coor==prop.Dirichlet(i)); end  
      prop.elements_Domain_D = (Nodes_DB==1)*1 + (Nodes_DB~=1)*(meshFEM.NE);  % Number of elements  on the Dirichlet Domain
      Nodes_DD = unique(meshFEM.conec(prop.elements_Domain_D,:));             % Number of all nodes on the Dirichlet Domain
      NND = length(Nodes_DD);  NED = length(Nodes_DB); 
      if     isequal(TAG,'C-D'); M_OmegaD = m_PDE*NED; 
      elseif isequal(TAG,'C-C'); M_OmegaD = m_PDE*NND; 
      end
    end
end

Nodes_Din = []; Nodes_Nin = [];
if not(isempty(prop.Dirichlet))
    Nodes_Din = zeros(1,length(prop.Dirichlet));
    for i=1:length(prop.Dirichlet)
        Nodes_Din(i) = find(meshFEM.coor==prop.Dirichlet(i)); % Number of nodes where are applied the Boundary Dirichlet inputs
    end
end
if not(isempty(prop.Neumann))
    Nodes_Nin = zeros(1,length(prop.Neumann));
    for i=1:length(prop.Neumann)
        Nodes_Nin(i) = find(meshFEM.coor==prop.Neumann(i));   % Number of nodes where are applied the Boundary Neumann inputs
    end
end

% Indices of degrees of freedom associated with Dirichlet BC
dof_DirBC = []; 
for i=1:n_PDE
    for j=1:length(Nodes_Din)
        dof_DirBC = vertcat(dof_DirBC,Nodes_Din(j)+(i-1)*NN);
    end
end 

% Indices of degrees of freedom associated with boundary inputs
dof_Din = []; dof_Nin = []; dof_matrix = reshape(1:n_PDE*NN,NN,n_PDE);
if not(isempty(Nodes_Din))
    dof_Din = reshape(dof_matrix(Nodes_Din,:).*prop.Didx,1,n_PDE*length(Nodes_Din));
    dof_Din = dof_Din(dof_Din~=0);
end
if not(isempty(Nodes_Nin))
    dof_Nin = reshape(dof_matrix(Nodes_Nin,:).*prop.Nidx,1,n_PDE*length(Nodes_Nin));
    dof_Nin = dof_Nin(dof_Nin~=0);
end

%% Conditions for errors
if isequal(TAG,'C-D') && meshFEM.order > 1
    error('C-D only supports FEM order 1. If you want to use FEM order > 1, please choose C-C')
end
   
if strcmp(FEM_method,'mLLM') || strcmp(FEM_method,'HR') || strcmp(FEM_method,'GHP')
    % Necessary condition to apply the methods:  m_PDE >= n_PDE
    if m_PDE<n_PDE  
       error('The differential operator "F" of dimension (m x n) must satisfy m >= n to apply the discretization method')
    end
end

if not(isequal(length(Nodes_Din)+length(Nodes_Nin),2))  
    error('All boundary points must be specified as Dirichlet or Neumann')
end

%%  Allocate memory

propel = cell(NE,1);  Shape1D = cell(NE,1); 

% Local matrices
Mv_el = cell(NE,1);  
b_el  = cell(NE,1);
BT_el = cell(NE,1);  
BV_el = cell(NE,1); 
% Global matrices
Mv = zeros(N_Omega);        
b  = zeros(N_Omega,1);
BT = zeros(N_Omega,N_Omega);
BV = zeros(M_Omega,N_Omega);

if strcmp(FEM_method,'LM') 
    % Local matrices
    Kr_el   = cell(NE,1);
    BLM_el  = cell(NE,1);
    BLAM_el = cell(NE,1);
    % Global matrices
    Kr   = zeros(N_Omega);
    BLM  = zeros(N_Omega); 
    BLAM = zeros(N_Omega); 
elseif strcmp(FEM_method,'PM')
    Kr_el   = cell(NE,1);  
    Kinf_el = cell(NE,1);
    BPM_el  = cell(NE,1);
    % Global matrices
    Kr   = zeros(N_Omega); 
    Kinf = zeros(N_Omega);
    BPM  = zeros(N_Omega);
elseif strcmp(FEM_method,'HR')
    % Local matrices
    Ft_el  = cell(NE,1);  
    BFt_el = cell(NE,1);
    Ce_el  = cell(NE,1);
    % Global matrices
    Ft = zeros(N_Omega,M_Omega); 
    Ce = zeros(M_Omega);
elseif strcmp(FEM_method,'GHP')
    % Local matrices
    Ft_el  = cell(NE,1);  
    BFt_el = cell(NE,1); 
    Me_el  = cell(NE,1);  
    Ke_el  = cell(NE,1);
    % Global matrices
    Ft = zeros(N_Omega,M_Omega); 
    Me = zeros(M_Omega);  
    Ke = zeros(M_Omega);
elseif strcmp(FEM_method,'mLLM')
    % Local matrices
    FDt_el  = cell(NE,1); 
    BFDt_el = cell(NE,1); 
    Kr_el   = cell(NE,1);  
    KD_el   = cell(NE,1);  
    CeD_el  = cell(NE,1);
    % Global matrices
    Kr  = zeros(N_Omega);
    KD  = zeros(N_Omega);
    FDt = zeros(N_Omega,M_Omega);  
    CeD = zeros(M_Omega);
end

prop.C = @(x) inv(prop.K(x));
% Spatial FEM discretization
for el=1:NE
    % Element properties and Shape functions
    propel{el} = elementProp1D(el,meshFEM,prop);   Shape1D{el} = shapefunctions1D(propel{el},prop); propel1D{el}.shapeFcn = Shape1D{el};

    % Local matrices
    Mv_el{el}  = int_1D( @(x) Shape1D{el}.Np(x)'*prop.M(x)*Shape1D{el}.Np(x) ,propel{el}.coor(1),propel{el}.coor(end),20);
    b_el{el}   = int_1D( @(x) Shape1D{el}.Np(x)'*prop.b(x),propel{el}.coor(1),propel{el}.coor(end),20);
    if not(isempty(prop.Dirichlet))
        BT_el{el} = bint_1D('N',prop, @(s) Shape1D{el}.Np(s)'*Shape1D{el}.Nt(s),propel{el}.coor(1),propel{el}.coor(end));     
    else
        BT_el{el} = (Shape1D{el}.Np(propel{el}.coor(end))'*Shape1D{el}.Nt(propel{el}.coor(end))) - (Shape1D{el}.Np(propel{el}.coor(1))'*Shape1D{el}.Nt(propel{el}.coor(1)));
    end
    % Global matrices
    Mv  = Mv + (propel{el}.Lp'*Mv_el{el}*propel{el}.Lp);  %  "Global mass matrix"  
    b   = b  + (propel{el}.Lp'*b_el{el});                 %  "Global body force"
    BT  = BT + (propel{el}.Lp'*BT_el{el}*propel{el}.Lp);  %  Intermediate matrix to define "Global boundary tractions map"
    
    if isequal(TAG,'C-D')

        % Local matrix
        BV_el{el}  = bint_1D('D',prop, @(s) Shape1D{el}.Ne0(s)'*propel{el}.Fb(s)'*Shape1D{el}.Nv(s),propel{el}.coor(1),propel{el}.coor(end));
        % Global matrix
        BV  = BV + (propel{el}.Le0'*BV_el{el}*propel{el}.Lp);  %  Intermediate matrix to define "Global boundary velocities map"
        
        if strcmp(FEM_method,'LM') 
            % Local matrices
            Kr_el{el}   = int_1D( @(x) Shape1D{el}.FNp(x)'*prop.K(x)*Shape1D{el}.FNp(x),propel{el}.coor(1),propel{el}.coor(end),20);
            BLM_el{el}  = bint_1D('D',prop, @(s) Shape1D{el}.Nlam(s)'*Shape1D{el}.Np(s),propel{el}.coor(1),propel{el}.coor(end));
            BLAM_el{el} = bint_1D('D',prop, @(s) Shape1D{el}.Nlam(s)'*Shape1D{el}.Nv(s),propel{el}.coor(1),propel{el}.coor(end));
            % Global matrices
            Kr   = Kr   + (propel{el}.Lp'*Kr_el{el}*propel{el}.Lp);    % "Global displacement-based stiffness matrix"
            BLM  = BLM  + (propel{el}.Lp'*BLM_el{el}*propel{el}.Lp);   %  Intermediate matrix to define "Global matrix B_lam"
            BLAM = BLAM + (propel{el}.Lp'*BLAM_el{el}*propel{el}.Lp);  %  Intermediate matrix to define "Global boundary velocity map B_LM"
        elseif strcmp(FEM_method,'PM')
            % Local matrices
            Kr_el{el}   = int_1D( @(x) Shape1D{el}.FNp(x)'*prop.K(x)*Shape1D{el}.FNp(x),propel{el}.coor(1),propel{el}.coor(end),20);
            Kinf_el{el} = bint_1D('D',prop, @(s) Shape1D{el}.Np(s)'*Shape1D{el}.Np(s),propel{el}.coor(1),propel{el}.coor(end));
            BPM_el{el}  = bint_1D('D',prop, @(s) Shape1D{el}.Np(s)'*Shape1D{el}.Nv(s),propel{el}.coor(1),propel{el}.coor(end));    
            % Global matrices
            Kr   = Kr   + (propel{el}.Lp'*Kr_el{el}*propel{el}.Lp);    %  "Global displacement-based stiffness matrix"
            Kinf = Kinf + (propel{el}.Lp'*Kinf_el{el}*propel{el}.Lp);  %  "Global Penalty-based stiffness matrix"
            BPM  = BPM  + (propel{el}.Lp'*BPM_el{el}*propel{el}.Lp);   %  Intermediate matrix to define "Global boundary displacement map B_PM"
        elseif strcmp(FEM_method,'HR')
            % Local matrices
            BFt_el{el} = bint_1D('D',prop, @(s) Shape1D{el}.Np(s)'*propel{el}.Fb(s)*Shape1D{el}.Ne0(s),propel{el}.coor(1),propel{el}.coor(end));    
            Ft_el{el}  = int_1D( @(x) Shape1D{el}.FNp(x)'*Shape1D{el}.Ne0(x),propel{el}.coor(1),propel{el}.coor(end),20)-BFt_el{el};
            Ce_el{el}  = int_1D( @(x) Shape1D{el}.Ne0(x)'*prop.C(x)*Shape1D{el}.Ne0(x),propel{el}.coor(1),propel{el}.coor(end),20);
            % Global matrices
            Ft = Ft + (propel{el}.Lp'*Ft_el{el}*propel{el}.Le0);   %  Transpose of "Global discretized operator" 
            Ce = Ce + (propel{el}.Le0'*Ce_el{el}*propel{el}.Le0);  %  "Global compliance matrix"
        elseif strcmp(FEM_method,'GHP')
            % Local matrices
            BFt_el{el} = bint_1D('D',prop, @(s) Shape1D{el}.Np(s)'*propel{el}.Fb(s)*Shape1D{el}.Ne0(s),propel{el}.coor(1),propel{el}.coor(end));    
            Ft_el{el}  = int_1D( @(x) Shape1D{el}.FNp(x)'*Shape1D{el}.Ne0(x),propel{el}.coor(1),propel{el}.coor(end),20)-BFt_el{el};
            Me_el{el}  = int_1D( @(x) Shape1D{el}.Ne0(x)'*Shape1D{el}.Ne0(x),propel{el}.coor(1),propel{el}.coor(end),20);
            Ke_el{el}  = int_1D( @(x) Shape1D{el}.Ne0(x)'*prop.K(x)*Shape1D{el}.Ne0(x),propel{el}.coor(1),propel{el}.coor(end),20);
            % Global matrices
            Ft = Ft + (propel{el}.Lp'*Ft_el{el}*propel{el}.Le0);   %  Transpose of "Global discretized operator" 
            Me = Me + (propel{el}.Le0'*Me_el{el}*propel{el}.Le0);  %  "Global Me matrix"
            Ke = Ke + (propel{el}.Le0'*Ke_el{el}*propel{el}.Le0);  %  "Global strain-based stiffness matrix"
        elseif strcmp(FEM_method,'mLLM')
            % Local matrices
            Kr_el{el}   = int_1D( @(x) Shape1D{el}.FNp(x)'*prop.K(x)*Shape1D{el}.FNp(x),propel{el}.coor(1),propel{el}.coor(end),20);
            % Global matrices
            Kr  = Kr  + (propel{el}.Lp'*Kr_el{el}*propel{el}.Lp);    %  "Global displacement-based stiffness matrix"
            if not(isempty(prop.Dirichlet))
                BFDt_el{el} = bint_1D('D',prop, @(s) Shape1D{el}.Np(s)'*propel{el}.Fb(s)*Shape1D{el}.Ne0(s),propel{el}.coor(1),propel{el}.coor(end));    
                FDt_el{el}  = sum(el==prop.elements_Domain_D)*((1/beta)*int_1D( @(x) Shape1D{el}.FNp(x)'*Shape1D{el}.Ne0(x),propel{el}.coor(1),propel{el}.coor(end),20)-BFDt_el{el});
                KD_el{el}   = (1/beta)*sum(el==prop.elements_Domain_D)*Kr_el{el};
                CeD_el{el}  = (1/beta)*sum(el==prop.elements_Domain_D)*int_1D( @(x) Shape1D{el}.Ne0(x)'*prop.C(x)*Shape1D{el}.Ne0(x),propel{el}.coor(1),propel{el}.coor(end),20);
                % Global matrices
                FDt = FDt + (propel{el}.Lp'*FDt_el{el}*propel{el}.Le0);  %  Transpose of "Global discretized operator on Omega_D" 
                KD  = KD  + (propel{el}.Lp'*KD_el{el}*propel{el}.Lp);    %  "Global Dirichlet stiffness matrix on Omega_D"
                CeD = CeD + (propel{el}.Le0'*CeD_el{el}*propel{el}.Le0); %  "Global compliance matrix on Omega_D"
            end
        end

    elseif isequal(TAG,'C-C')

        % Local matrix
        BV_el{el}  = bint_1D('D',prop, @(s) Shape1D{el}.Ne(s)'*propel{el}.Fb(s)'*Shape1D{el}.Nv(s),propel{el}.coor(1),propel{el}.coor(end));
        % Global matrix
        BV  = BV + (propel{el}.Le'*BV_el{el}*propel{el}.Lp);  %  Intermediate matrix to define "Global boundary velocities map"
        
        if strcmp(FEM_method,'LM') 
            % Local matrices
            Kr_el{el}   = int_1D( @(x) Shape1D{el}.FNp(x)'*prop.K(x)*Shape1D{el}.FNp(x),propel{el}.coor(1),propel{el}.coor(end),20);
            BLM_el{el}  = bint_1D('D',prop, @(s) Shape1D{el}.Nlam(s)'*Shape1D{el}.Np(s),propel{el}.coor(1),propel{el}.coor(end));
            BLAM_el{el} = bint_1D('D',prop, @(s) Shape1D{el}.Nlam(s)'*Shape1D{el}.Nv(s),propel{el}.coor(1),propel{el}.coor(end));
            % Global matrices
            Kr   = Kr   + (propel{el}.Lp'*Kr_el{el}*propel{el}.Lp);    % "Global displacement-based stiffness matrix"
            BLM  = BLM  + (propel{el}.Lp'*BLM_el{el}*propel{el}.Lp);   %  Intermediate matrix to define "Global matrix B_lam"
            BLAM = BLAM + (propel{el}.Lp'*BLAM_el{el}*propel{el}.Lp);  %  Intermediate matrix to define "Global boundary velocity map B_LM"
        elseif strcmp(FEM_method,'PM')
            % Local matrices
            Kr_el{el}   = int_1D( @(x) Shape1D{el}.FNp(x)'*prop.K(x)*Shape1D{el}.FNp(x),propel{el}.coor(1),propel{el}.coor(end),20);
            Kinf_el{el} = bint_1D('D',prop, @(s) Shape1D{el}.Np(s)'*Shape1D{el}.Np(s),propel{el}.coor(1),propel{el}.coor(end));
            BPM_el{el}  = bint_1D('D',prop, @(s) Shape1D{el}.Np(s)'*Shape1D{el}.Nv(s),propel{el}.coor(1),propel{el}.coor(end));    
            % Global matrices
            Kr   = Kr   + (propel{el}.Lp'*Kr_el{el}*propel{el}.Lp);    %  "Global displacement-based stiffness matrix"
            Kinf = Kinf + (propel{el}.Lp'*Kinf_el{el}*propel{el}.Lp);  %  "Global Penalty-based stiffness matrix"
            BPM  = BPM  + (propel{el}.Lp'*BPM_el{el}*propel{el}.Lp);   %  Intermediate matrix to define "Global boundary displacement map B_PM"
        elseif strcmp(FEM_method,'HR')
            % Local matrices
            BFt_el{el} = bint_1D('D',prop, @(s) Shape1D{el}.Np(s)'*propel{el}.Fb(s)*Shape1D{el}.Ne(s),propel{el}.coor(1),propel{el}.coor(end));    
            Ft_el{el}  = int_1D( @(x) Shape1D{el}.FNp(x)'*Shape1D{el}.Ne(x),propel{el}.coor(1),propel{el}.coor(end),20)-BFt_el{el};
            Ce_el{el}  = int_1D( @(x) Shape1D{el}.Ne(x)'*prop.C(x)*Shape1D{el}.Ne(x),propel{el}.coor(1),propel{el}.coor(end),20);
            % Global matrices
            Ft = Ft + (propel{el}.Lp'*Ft_el{el}*propel{el}.Le);  %  Transpose of "Global discretized operator" 
            Ce = Ce + (propel{el}.Le'*Ce_el{el}*propel{el}.Le);  %  "Global compliance matrix"
        elseif strcmp(FEM_method,'GHP')
            % Local matrices
            BFt_el{el} = bint_1D('D',prop, @(s) Shape1D{el}.Np(s)'*propel{el}.Fb(s)*Shape1D{el}.Ne(s),propel{el}.coor(1),propel{el}.coor(end));    
            Ft_el{el}  = int_1D( @(x) Shape1D{el}.FNp(x)'*Shape1D{el}.Ne(x),propel{el}.coor(1),propel{el}.coor(end),20)-BFt_el{el};
            Me_el{el}  = int_1D( @(x) Shape1D{el}.Ne(x)'*Shape1D{el}.Ne(x),propel{el}.coor(1),propel{el}.coor(end),20);
            Ke_el{el}  = int_1D( @(x) Shape1D{el}.Ne(x)'*prop.K(x)*Shape1D{el}.Ne(x),propel{el}.coor(1),propel{el}.coor(end),20);
            % Global matrices
            Ft = Ft + (propel{el}.Lp'*Ft_el{el}*propel{el}.Le);  %  Transpose of "Global discretized operator" 
            Me = Me + (propel{el}.Le'*Me_el{el}*propel{el}.Le);  %  "Global Me matrix"
            Ke = Ke + (propel{el}.Le'*Ke_el{el}*propel{el}.Le);  %  "Global strain-based stiffness matrix"
        elseif strcmp(FEM_method,'mLLM')
            % Local matrices
            Kr_el{el}   = int_1D( @(x) Shape1D{el}.FNp(x)'*prop.K(x)*Shape1D{el}.FNp(x),propel{el}.coor(1),propel{el}.coor(end),20);
            % Global matrices
            Kr  = Kr  + (propel{el}.Lp'*Kr_el{el}*propel{el}.Lp);    %  "Global displacement-based stiffness matrix"
            if not(isempty(prop.Dirichlet))
                BFDt_el{el} = bint_1D('D',prop, @(s) Shape1D{el}.Np(s)'*propel{el}.Fb(s)*Shape1D{el}.Ne(s),propel{el}.coor(1),propel{el}.coor(end));    
                FDt_el{el}  = sum(el==prop.elements_Domain_D)*((1/beta)*int_1D( @(x) Shape1D{el}.FNp(x)'*Shape1D{el}.Ne(x),propel{el}.coor(1),propel{el}.coor(end),20)-BFDt_el{el});
                KD_el{el}   = (1/beta)*sum(el==prop.elements_Domain_D)*Kr_el{el};
                CeD_el{el}  = (1/beta)*sum(el==prop.elements_Domain_D)*int_1D( @(x) Shape1D{el}.Ne(x)'*prop.C(x)*Shape1D{el}.Ne(x),propel{el}.coor(1),propel{el}.coor(end),20);
                % Global matrices
                FDt = FDt + (propel{el}.Lp'*FDt_el{el}*propel{el}.Le);   %  Transpose of "Global discretized operator on Omega_D" 
                KD  = KD  + (propel{el}.Lp'*KD_el{el}*propel{el}.Lp);    %  "Global Dirichlet stiffness matrix on Omega_D"
                CeD = CeD + (propel{el}.Le'*CeD_el{el}*propel{el}.Le);   %  "Global compliance matrix on Omega_D"
            end
        end          
    end

%     % Progress in creating the model
%     progress = strcat('Element:',num2str(el),'/',num2str(NE));  % progress = strcat(num2str(round((el/NE)*100)),'%');
%     disp(progress)

end

%% Definition of "Global boundary velocities map" and "Global boundary tractions map"

if strcmp(FEM_method,'LM')
    if isempty(dof_Din); B_LM = []; else; B_LM = BLM(dof_DirBC,dof_Din); end
    if isempty(dof_Nin); B_tN = []; else; B_tN = BT(:,dof_Nin); end
    B_lam = BLAM(dof_DirBC,:);
elseif strcmp(FEM_method,'PM')
    if isempty(dof_Din); B_PM = []; else; B_PM = BPM(:,dof_Din); end
    if isempty(dof_Nin); B_tN = []; else; B_tN = BT(:,dof_Nin); end
elseif strcmp(FEM_method,'HR')
    if isempty(dof_Din); B_vD = []; else; B_vD = BV(:,dof_Din); end
    if isempty(dof_Nin); B_tN = []; else; B_tN = BT(:,dof_Nin); end
elseif strcmp(FEM_method,'GHP')
    invMe = inv(Me);
    if isempty(dof_Din); Bv   = []; else; Bv   = invMe*BV(:,dof_Din); end
    if isempty(dof_Nin); B_tN = []; else; B_tN = BT(:,dof_Nin); end
    Fx = invMe*(Ft');
elseif strcmp(FEM_method,'mLLM')
    vec_eD = []; 
    if isequal(TAG,'C-D')
        vec_eD = prop.elements_Domain_D;
        CeD = CeD(vec_eD,vec_eD); 
        FDt = FDt(:,vec_eD); 
    end
    if isequal(TAG,'C-C')
        for i=1:m_PDE; vec_eD = vertcat(vec_eD,Nodes_DD+(i-1)*NN); end
        CeD = CeD(vec_eD,vec_eD); 
        FDt = FDt(:,vec_eD); 
    end
    if isempty(dof_Din); BD   = []; else; BD   = BV(vec_eD,dof_Din); end
    if isempty(dof_Nin); B_tN = []; else; B_tN = BT(:,dof_Nin); end
end

%% Construction of the models

% Symplectic matrix
J = [zeros(N_Omega) -eye(N_Omega);
     eye(N_Omega)  zeros(N_Omega)];

if strcmp(FEM_method,'LM')
    % General information
    model.method     = FEM_method;
    model.prop       = prop;
    model.Mesh       = meshFEM;
    model.propel     = propel;
    model.N_elements = NE; 
    model.N_nodes    = NN; 
    model.Nodes_Din  = Nodes_Din;
    model.Nodes_Nin  = Nodes_Nin;
    model.N_Omega    = N_Omega;
    model.dim_Lambda = length(dof_DirBC);
    % Matrices PLS-DAE
    model.M     = Mv;
    model.Kr    = Kr;
    model.b     = b;
    model.B_lam = B_lam; 
    model.B_tN  = B_tN;
    model.B_LM  = B_LM;
    % Matrices for eigenmodes
    J = [zeros(N_Omega) -eye(N_Omega) -B_lam';
         eye(N_Omega)  zeros(N_Omega) zeros(N_Omega,model.dim_Lambda);
         B_lam zeros(model.dim_Lambda,N_Omega) zeros(model.dim_Lambda)];
    Q = blkdiag(inv(Mv),Kr,eye(model.dim_Lambda));
    model.A = J*Q;
    model.E = blkdiag(eye(N_Omega),eye(N_Omega),zeros(model.dim_Lambda));

elseif strcmp(FEM_method,'PM')
    % General information
    model.method     = FEM_method;
    model.prop       = prop;
    model.Mesh       = meshFEM;
    model.propel     = propel;
    model.N_elements = NE; 
    model.N_nodes    = NN; 
    model.Nodes_Din  = Nodes_Din;
    model.Nodes_Nin  = Nodes_Nin;
    model.N_Omega    = N_Omega;
    % Matrices PLS
    model.M    = Mv;
    model.Kr   = Kr;
    model.Kinf = beta_inf*Kinf; 
    model.b    = b;
    model.B_tN = B_tN;
    model.B_PM = beta_inf*B_PM;
    model.K_PM = model.Kr+model.Kinf;
    % Matrices for eigenmodes
    model.A = J*blkdiag(inv(Mv),model.K_PM);
    model.E = blkdiag(eye(N_Omega),eye(N_Omega));

elseif strcmp(FEM_method,'HR')
    % General information
    model.method     = FEM_method;
    model.prop       = prop;
    model.Mesh       = meshFEM;
    model.propel     = propel;
    model.N_elements = NE; 
    model.N_nodes    = NN; 
    model.Nodes_Din  = Nodes_Din;
    model.Nodes_Nin  = Nodes_Nin;
    model.N_Omega    = N_Omega;
    model.M_Omega    = M_Omega;
    % Matrices PHS
    model.M    = Mv;
    model.Ce   = Ce;
    model.F    = Ft';
    model.b    = b;
    model.B_tN = B_tN;
    model.B_vD = B_vD;
    % Additional matrices PLS
    model.K_HR = model.F'*inv(Ce)*model.F;
    model.B_HR = cond_product(-model.F'*inv(Ce),B_vD);
    % Matrices for eigenmodes
    model.A = J*blkdiag(inv(Mv),model.K_HR);
    model.E = blkdiag(eye(N_Omega),eye(N_Omega));

elseif strcmp(FEM_method,'GHP')
    % General information
    model.method     = FEM_method;
    model.prop       = prop;
    model.Mesh       = meshFEM;
    model.propel     = propel;
    model.N_elements = NE; 
    model.N_nodes    = NN; 
    model.Nodes_Din  = Nodes_Din;
    model.Nodes_Nin  = Nodes_Nin;
    model.N_Omega    = N_Omega;
    model.M_Omega    = M_Omega;
    % Matrices PHS
    model.M    = Mv;
    model.Ke   = Ke;
    model.Fx   = Fx;
    model.b    = b;
    model.B_tN = B_tN;
    model.Bv   = Bv;
    % Additional matrices PLS
    model.K_GHP = model.Fx'*Ke*model.Fx;
    model.B_GHP = cond_product(-model.Fx'*Ke,Bv);
    % Matrices for eigenmodes
    model.A = J*blkdiag(inv(Mv),model.K_GHP);
    model.E = blkdiag(eye(N_Omega),eye(N_Omega));

elseif strcmp(FEM_method,'mLLM')
    % General information
    model.method     = FEM_method;
    model.prop       = prop;
    model.Mesh       = meshFEM;
    model.propel     = propel;
    model.N_elements = NE; 
    model.N_nodes    = NN; 
    model.Nodes_Din  = Nodes_Din;
    model.Nodes_Nin  = Nodes_Nin;
    model.N_Omega    = N_Omega;
    model.M_OmegaD   = M_OmegaD;
    % Matrices PHS
    model.M    = Mv;
    model.Kr   = Kr;
    model.KD   = KD;
    model.CeD  = CeD;
    model.FD   = FDt';
    model.b    = b;
    model.B_tN = B_tN;
    model.BD   = BD; 
    % Additional matrices PLS
    model.K_LLM = Kr-KD+model.FD'*inv(CeD)*model.FD;
    model.B_LLM = cond_product(-model.FD'*inv(CeD),BD);
    % Matrices for eigenmodes
    model.A = J*blkdiag(inv(Mv),model.K_LLM);
    model.E = blkdiag(eye(N_Omega),eye(N_Omega));

end



end

% Conditional product
function val = cond_product(A,B)

    if isempty(A) || isempty(B)
        val = [];
    else
        val = A*B;
    end

end