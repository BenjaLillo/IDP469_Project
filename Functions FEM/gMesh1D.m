function mesh = gMesh1D(prop,NE,order)

NN=order*NE+1;
coor=linspace(prop.dom(1),prop.dom(2),NN)'; 
conec=(0:order:NN-order)'+(1:order+1);

mesh.NE = NE;
mesh.coor = coor';
mesh.conec = conec;
mesh.order = order;

end