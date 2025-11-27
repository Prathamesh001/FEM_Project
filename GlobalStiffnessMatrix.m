%clear all
clc

%Initiate Global Stiffness Matrix
K = zeros(39,39);
M = zeros(39,39);
Coords = zeros(39, 2);
for i = 1:13
    Coords(i,:) = [(i-1)*0.0254, -0.0381];
end
for i = 14:26
    Coords(i,:) = [(i-14)*0.0254, 0];
end
for i = 27:39
    Coords(i,:) = [(i-27)*0.0254, 0.0381];
end
Coords;
   
Conn = [1 2 15 14;
    14 15 28 27;
    2 3 16 15;
    15 16 29 28;
    3 4 17 16;
    16 17 30 29;
    4 5 18 17;
    17 18 31 30;
    5 6 19 18;
    18 19 32 31;
    6 7 20 19;
    19 20 33 32;
    7 8 21 20;
    20 21 34 33;
    8 9 22 21;
    21 22 35 34;
    9 10 23 22;
    22 23 36 35;
    10 11 24 23;
    23 24 37 36;
    11 12 25 24;
    24 25 38 37;
    12 13 26 25;
    25 26 39 38;];
for i = 1:height(Conn)
    conn_idx = Conn(i,:);
    node_1 = Conn(i, 1);
    node_2 = Conn(i, 2);
    node_3 = Conn(i, 3);
    node_4 = Conn(i, 4);
    x1 = Coords(node_1, 1);
    y1 = Coords(node_1, 2);
    x2 = Coords(node_2, 1);
    y2 = Coords(node_2, 2);
    x3 = Coords(node_3, 1);
    y3 = Coords(node_3, 2);
    x4 = Coords(node_4, 1);
    y4 = Coords(node_4, 2);
   
    K_local = Transient_Rect_K(x1,y1,x2,y2,x3,y3,x4,y4,1,1);
    M_local = Transient_Rect_M(x1,y1,x2,y2,x3,y3,x4,y4,1);
    K([conn_idx],[conn_idx]) = K([conn_idx],[conn_idx]) + K_local;
    M([conn_idx],[conn_idx]) = M([conn_idx],[conn_idx]) + M_local;
end
K
M
K_Modified = K([[1:12],[14:25],[27:38]],[[1:12],[14:25],[27:38]]);
M_Modified = M([[1:12],[14:25],[27:38]],[[1:12],[14:25],[27:38]]);
t = 0;
delta_t = 0.001;
td = 2.5;
gamma = 1/2;
beeta = 1/2;
u = Neumark_Beta(K_Modified,M_Modified,t,delta_t,td,gamma,beeta);