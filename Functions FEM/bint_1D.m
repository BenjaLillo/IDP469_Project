function I = bint_1D(tag,prop,f,a,b)  % Boundary integration 1D

if isequal(tag,'D')
    BC_var = prop.Dirichlet;
else
    BC_var = prop.Neumann;
end

s = [];
if not(isempty(BC_var))
    s=zeros(1,length(BC_var));
    for i=1:length(prop.Dirichlet)
        s_idx = find(prop.dom == BC_var(i));
        s(i) = prop.dom(s_idx);
    end
end

s = s(s>=a & s<=b);

if s==a
    I = f(a);
elseif s==b
    I = f(b);
else
    I = 0*f(a);
end

end