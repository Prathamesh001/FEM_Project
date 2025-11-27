function [a] = Neumark_Beta(K,M,t,delta_t,td,gamma,beeta)

C = zeros(length(K),length(K));
P0 = @(teme) [11.25;zeros(11,1);11.25;zeros(11,1);11.25;zeros(11,1)]; %make (teme) to t

%t = 0;
t0 = t;
%delta_t = 0.01;
%td = 10;
%gamma = 1/2;
%beeta = 1/4;
un = zeros(length(K), 1);
udn = zeros(length(K), 1);
disp('P0, C, K, udn, un, M')
size(P0(t))
size(C)
size(K)
size(udn)
size(un)
size(M)
uddn = M\(P0(t)- C*udn - K*un)
a0 = 1/(beeta*(delta_t^2));
a1 = gamma/(beeta*delta_t);
a2 = 1/(beeta*delta_t);
a3 = (1/(2*beeta))-1;
a4 = (gamma/beeta)-1;
a5 = ((gamma/(beeta))-2)*(delta_t/2);
a6 = (1-gamma)*delta_t;
a7 = gamma*delta_t;

Kcap = K +a0*M +a1*C;
j = 1;
for n = 0:(td/delta_t-1)
    tnplusone = (n+1)*delta_t;
    pcapnplusone = P0(tnplusone)+M*(a0*un(:, j) + a2*udn(:, j) + a3*uddn(:, j)) + C*(a1*un(:, j) + a4*udn(:, j) + a5*uddn(:, j));
    % size(inv(Kcap))
    % size(pcapnplusone)
    un(:, j+1) = inv(Kcap)*pcapnplusone;
    uddn(:, j+1) = a0*(un(:, j+1) - un(:, j)) - a2*udn(:, j) - a3*uddn(:, j);
    udn(:, j+1) = udn(:, j) + a6*uddn(:, j) + a7*uddn(:, j+1);
    j = j+1;
end
for k = 1:height(M)
    plot(t0:delta_t:tnplusone, un(k,:), 'DisplayName', sprintf('Displacement Response of DOF %d', k))
    hold on
    legend show;
end
title('Response of System')
xlabel('Time')
ylabel('Displacement')
hold off
a = un(1,:);
figure;
plot(t0:delta_t:tnplusone, un(1,:), 'DisplayName', sprintf('Displacement Response of DOF %d', 1))
hold on
legend show;
title('Response of Tip')
xlabel('Time')
ylabel('Displacement')
hold off
end