function propel = elementProp1D(el,meshFEM,prop)

propel.element  = el;  %  Number of element
conec_el = meshFEM.conec(el,:);
coor_el  = meshFEM.coor(conec_el);
mesh_order = meshFEM.order;

% Boundary operator Qb(s) = Pb(s)
n1_hat = @(s) -1*(s==prop.dom(1)) + 1*(s==prop.dom(2)); % normal unit vector to the boundary
Fb = @(s)  prop.F1'*n1_hat(s);


% Location matrices (Global to Local)
n_PDE = size(prop.F0,2); m_PDE = size(prop.F0,1); NN = length(meshFEM.coor); NNel = mesh_order+1;
dof_p = n_PDE*NN; Lp = zeros(NNel*n_PDE,dof_p);   dof_e = m_PDE*NN; Le = zeros(NNel*m_PDE,dof_e);  
Le0 = []; L0 = zeros(1,NN-1); L0(el) = 1;
for i=1:n_PDE
    Lp((i-1)*NNel+1:i*NNel,(i-1)*NN+(mesh_order*(el-1)+1:mesh_order*(el-0)+1)) = eye(NNel);
end
for j=1:m_PDE
    Le((j-1)*NNel+1:j*NNel,(j-1)*NN+(mesh_order*(el-1)+1:mesh_order*(el-0)+1)) = eye(NNel);
    Le0 = blkdiag(Le0,L0);
end


% % Displacements
% if isequal(prop.displacements,'P2') | isequal(prop.displacements,'P1')
%     propel.Lp = Lp;  %  Location matrix for Np(x) interpolated variables
% end
% % Strains and Stresses
% if isequal(prop.strain_stress,'P2') | isequal(prop.strain_stress,'P1')
%     propel.Le = Le;  %  Location matrix for Ne(x) interpolated variables
% elseif isequal(prop.strain_stress,'P0')
%     propel.Le = Le0; %  Location matrix for Ne0(x) interpolated variables
% end


% Definition of the element properties
propel.coor  = coor_el;    %  Element node coordinates
propel.conec = conec_el;   %  Element conectivity
propel.order = mesh_order; %  Finite element order / mesh order
propel.Fb = Fb;            %  Boundary operator Fb(s)
propel.Lp = Lp;  %  Location matrix for Np(x) interpolated variables
propel.Le = Le;  %  Location matrix for Ne(x) interpolated variables
propel.Le0 = Le0; %  Location matrix for Ne0(x) interpolated variables
end