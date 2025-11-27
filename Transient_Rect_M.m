function [M] = Transient_Rect_M(x1,y1,x2,y2,x3,y3,x4,y4, c)
syms Xi eta
Psi = (1/4).*[(1-Xi)*(1-eta), (1+Xi)*(1-eta), (1+Xi)*(1+eta), (1-Xi)*(1+eta)];
x = Psi(1)*x1+Psi(2)*x2+Psi(3)*x3+Psi(4)*x4;
y = Psi(1)*y1+Psi(2)*y2+Psi(3)*y3+Psi(4)*y4;
dx_dXi = diff(x, Xi);
dx_deta = diff(x, eta);
dy_dXi = diff(y, Xi);
dy_deta = diff(y, eta);
J = [dx_dXi,dx_deta;dy_dXi,dy_deta];
%J_star = inv(J)
det(J);
M = zeros(4,4);
zai = [-1/sqrt(3), 1/(sqrt(3))];
eta = [-1/sqrt(3), 1/(sqrt(3))];
for i = 1:4
    for j = 1:4
        for p = 1:2
            for k = 1:2
                Expr_of_G = c*Psi(i)*Psi(j)*det(J);
                func_of_G = matlabFunction(Expr_of_G);
    
                M(i,j) = M(i,j) + func_of_G(zai(p), eta(k));
            end
        end
    end
end
