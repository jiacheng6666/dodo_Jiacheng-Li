%% ---------- first_Jacobian_RTB10 ----------
clear; clc;
syms l1 l2 g real
syms lc1 lc2 m1 m2 real % Center of Mass + Mass
syms Iz1 Iz2 real  % Inertia 

syms t q1 q2 q1d q2d q1dd q2dd real
syms tau real

q = [q1 q2];
qd = [q1d q2d]; 
qdd = [q1dd q2dd];

% Define 2-link robot with mDH (modified Denavit Hartenberg)
d1 =   0     ;%TODO%
a1 =    0    ;%TODO%
alpha1 =  0  ;%TODO%
d2 =     0   ;%TODO%
a2 =    l1   ;%TODO%
alpha2 =  0  ;%TODO%


%and also it is cool

L(1) = Revolute('d',d1,'a',a1,'alpha',alpha1,'modified'); 
L(2) = Revolute('d',d2,'a',a2,'alpha',alpha2,'modified');

% set properties
L(1).I = [0 0 0; 0 Iz1 0; 0 0 Iz1];
L(1).m = m1; 
L(1).r = [lc1 0 0];

L(2).I = [0 0 0; 0 Iz2 0; 0 0 Iz2]; 
L(2).m = m2; 
L(2).r = [lc2 0 0];

% Gravity matrix
g_mat = [0 g 0]; 

% Initialize tool transformation matrix
T_matrix = [1 0 0 l2;
            0 1 0 0;
            0 0 1 0;
            0 0 0 1];


T_SE3 = SE3(T_matrix);


twolink = SerialLink(L,'name','twolinkRR','tool',T_SE3,'gravity',g_mat);

% get Transformation matrices
disp('0_T_1 transformation matrix:')
zero_T_1 = twolink.A(1, q);   
zero_T_1 = simplify(zero_T_1)

disp('1_T_2 transformation matrix:')
one_T_2 = twolink.A(2, q);
one_T_2 = simplify(one_T_2)

disp('0_T_2 transformation matrix:')
zero_T_2 = zero_T_1 * one_T_2;
zero_T_2 = simplify(zero_T_2)

disp('0_T_e transformation matrix:')
zero_T_e = twolink.fkine(q).T;
zero_T_e = simplify(zero_T_e)
