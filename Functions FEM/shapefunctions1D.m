function Shape1D = shapefunctions1D(propel,prop)

n_PDE = size(prop.F0,2); m_PDE = size(prop.F0,1); 
coor_el = propel.coor;   order = propel.order;


pol = p_basis(order,0); dpol = p_basis(order,1);  M = pol(coor_el'); 
Nh  = @(x) pol(x)/M;    dNh  = @(x) dpol(x)/M;

% In-domain shape functions
Shape1D.Nh  = @(x) Nh(x);
Shape1D.dNh = @(x) dNh(x);
Shape1D.Np   = @(x) kron(eye(n_PDE),Nh(x));
Shape1D.Ne   = @(x) kron(eye(m_PDE),Nh(x));
Shape1D.FNp  = @(x) kron(prop.F0,Nh(x)) + kron(prop.F1,dNh(x));
% Boundary shape functions (intermediate)
Shape1D.Nt = @(x) Shape1D.Np(x);
Shape1D.Nv = @(x) Shape1D.Np(x);
Shape1D.Nlam = @(x) Shape1D.Np(x);
% Constant shape functions
Shape1D.Ne0   = @(x) kron(eye(m_PDE),1);

end

% ------------------------------------------------------------------------

function p_eval = p_basis(order,d)  % polynomial bases

% d: order of the derivative of the polynomial

if d>order; error('error: d must be less or equal than order'); end

p = ones(1,order+1);
for i=1:d; p = polyder(p); end
p = [zeros(1,i) flip(p)];

p_eval=@(x) p.*x.^[zeros(1,i) 0:length(p)-length(zeros(1,i))-1];

end
