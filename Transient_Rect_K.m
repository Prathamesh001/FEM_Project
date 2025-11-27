function [K] = Transient_Rect_K(x1,y1,x2,y2,x3,y3,x4,y4, a11, a22)
syms Xi eta
Psi = (1/4).*[(1-Xi)*(1-eta), (1+Xi)*(1-eta), (1+Xi)*(1+eta), (1-Xi)*(1+eta)];
x = Psi(1)*x1+Psi(2)*x2+Psi(3)*x3+Psi(4)*x4;
y = Psi(1)*y1+Psi(2)*y2+Psi(3)*y3+Psi(4)*y4;
dPsi_dXi = diff(Psi, Xi);
dPsi_deta = diff(Psi, eta);
dx_dXi = diff(x, Xi);
dx_deta = diff(x, eta);
dy_dXi = diff(y, Xi);
dy_deta = diff(y, eta);
J = [dx_dXi,dx_deta;dy_dXi,dy_deta];
J_star = inv(J);
K = zeros(4,4);
zai = [-1/sqrt(3), 1/(sqrt(3))];
eta = [-1/sqrt(3), 1/(sqrt(3))];
det(J);
for i = 1:4
    for j = 1:4
        for p = 1:2
            for k = 1:2
                Expr_of_G = (a11*( (J_star(1,1)*dPsi_dXi(i) + J_star(1,2)*dPsi_deta(i)) * ...
                    (J_star(1,1)*dPsi_dXi(j) + J_star(1,2)*dPsi_deta(j)) ) + a22*( (J_star(2,1)*dPsi_dXi(i) + J_star(2,2)*dPsi_deta(i)) * ...
                    (J_star(2,1)*dPsi_dXi(j) + J_star(2,2)*dPsi_deta(j)) ))*det(J);
                func_of_G = matlabFunction(Expr_of_G);
    
                K(i,j) = K(i,j) + func_of_G(zai(p), eta(k));
            end
        end
    end
end
