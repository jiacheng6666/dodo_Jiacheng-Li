%% ===============================================================
%  2R Planar Arm: Lagrange (symbolic)  ->  Verify with RTB10 model
%  Step 1: hand-derived (symbolic) M, C, G
%  Step 2: Substitute RTB constants for symbolic verification
%  Step 3: verify with RTB10 SerialLink model
% ===============================================================

clear; clc;

%% ---------- Step 1: Lagrange formulation (symbolic) ---------------------

syms l1 l2 lc1 lc2 m1 m2 Iz1 Iz2 g real
syms q1 q2 q1d q2d q1dd q2dd real

q   = [q1; q2];
qd  = [q1d; q2d];
qdd = [q1dd; q2dd];

% COM positions in {0}
xc1 = lc1*cos(q1);                  yc1 = lc1*sin(q1);
xc2 = l1*cos(q1) + lc2*cos(q1+q2);  yc2 = l1*sin(q1) + lc2*sin(q1+q2);

% Linear velocities via Jacobians
Jv1 = jacobian([xc1; yc1], [q1 q2]);
Jv2 = jacobian([xc2; yc2], [q1 q2]);
v1  = Jv1*qd;   v1_sq = simplify(v1.'*v1);
v2  = Jv2*qd;   v2_sq = simplify(v2.'*v2);

% Angular velocities (planar)
omega1 = q1d;
omega2 = q1d + q2d;

% Kinetic energy
T = simplify( 1/2*m1*v1_sq + 1/2*Iz1*omega1^2 ...
            + 1/2*m2*v2_sq + 1/2*Iz2*omega2^2 )

% Potential energy
% NOTE: to match convention (g_mat = [0 +g 0]), gravity along +y
U = simplify( - ( m1*g*yc1 + m2*g*yc2 ) )

% Lagrangian
L = simplify(T - U)

% Lagrange equations: tau = d/dt(dL/dqdot) - dL/dq
dLdq   = [diff(L,q1);  diff(L,q2)];
dLdqd  = [diff(L,q1d); diff(L,q2d)];

% Matrix Chain Rule
x  = [q1; q2; q1d; q2d];          
xd = [q1d; q2d; q1dd; q2dd];      % First-order derivative
d_dt_dLdqd = simplify( jacobian(dLdqd, x) * xd );

tau_sym = simplify(d_dt_dLdqd - dLdq);

% 提取 M, G, 以及 C*qd（再由 Christoffel 得到 C）
[M_sym,~] = equationsToMatrix(tau_sym,[q1dd,q2dd]);  M_sym = simplify(M_sym);
G_sym     = simplify( subs(tau_sym,[q1dd q2dd q1d q2d],[0 0 0 0]) );
Cqd_sym   = simplify( tau_sym - M_sym*[q1dd; q2dd] - G_sym );



% Build C(q,qd) via Christoffel symbols
qvec = [q1 q2];
C_sym = sym(zeros(2));
for i = 1:2
  for j = 1:2
    cij = sym(0);
    for k = 1:2
      cijk = 1/2*( diff(M_sym(i,j), qvec(k)) + diff(M_sym(i,k), qvec(j)) ...
                 - diff(M_sym(j,k), qvec(i)) );
      cij = cij + cijk * qd(k);
    end
    C_sym(i,j) = simplify(cij);
  end
end

residual_C = simplify( Cqd_sym - C_sym*qd );

% Display handwritten MCG results
disp('== Symbolic results (from Lagrange) ==');
disp('M_sym(q) =');     pretty(M_sym)
disp('C_sym(q,qd) =');  pretty(C_sym)
disp('G_sym(q) =');     pretty(G_sym)
disp('Residual (Cqd - C*qd) should be [0;0]:'); pretty(residual_C)

%% ---------- Step 2: Substitute RTB constants for symbolic verification ----------
disp(' '); disp('== Symbolic substitution check (compare with RTB constants) ==');

% Define parameter values ​​for validation
pvals = struct( ...
    'l1', 0.5, 'l2', 0.4, ...
    'lc1', 0.25, 'lc2', 0.2, ...
    'm1', 2.0, 'm2', 1.5, ...
    'Iz1', 0.03, 'Iz2', 0.02, ...
    'g', 9.81 );

% Posture (Symbols are substituted into test points)
q_num   = [pi/6, pi/4];
qd_num  = [0.3, -0.2];

% Replace parameters and angles
M_eval = simplify(subs(M_sym, ...
    {'l1','l2','lc1','lc2','m1','m2','Iz1','Iz2','g','q1','q2'}, ...
    {pvals.l1,pvals.l2,pvals.lc1,pvals.lc2,pvals.m1,pvals.m2,pvals.Iz1,pvals.Iz2,pvals.g,q_num(1),q_num(2)}));

C_eval = simplify(subs(C_sym, ...
    {'l1','l2','lc1','lc2','m1','m2','Iz1','Iz2','g','q1','q2','q1d','q2d'}, ...
    {pvals.l1,pvals.l2,pvals.lc1,pvals.lc2,pvals.m1,pvals.m2,pvals.Iz1,pvals.Iz2,pvals.g,q_num(1),q_num(2),qd_num(1),qd_num(2)}));

G_eval = simplify(subs(G_sym, ...
    {'l1','l2','lc1','lc2','m1','m2','Iz1','Iz2','g','q1','q2'}, ...
    {pvals.l1,pvals.l2,pvals.lc1,pvals.lc2,pvals.m1,pvals.m2,pvals.Iz1,pvals.Iz2,pvals.g,q_num(1),q_num(2)}));




% Display handwritten MCG numerical results
disp('M(q) evaluated at RTB constants ='); vpa(M_eval, 6)
disp('C(q,qd) evaluated at RTB constants ='); vpa(C_eval, 6)
disp('G(q) evaluated at RTB constants ='); vpa(G_eval, 6)

%% --- Step 3: Verify with RTB10 ---
disp('== RTB10 dynamics matrices ==');

% Define parameter values ​​for validation(same as step 2)
l1 = 0.5; l2 = 0.4;
lc1 = 0.25; lc2 = 0.2;
m1 = 2.0; m2 = 1.5;
Iz1 = 0.03; Iz2 = 0.02;
g = 9.81;

% Creating a numerical model
L1 = Revolute('d',0,'a',0,'alpha',0,'m',m1,'r',[lc1 0 0], ...
              'I',[0 0 0;0 0 0;0 0 Iz1],'modified');
L2 = Revolute('d',0,'a',l1,'alpha',0,'m',m2,'r',[lc2 0 0], ...
              'I',[0 0 0;0 0 0;0 0 Iz2],'modified');

twolink = SerialLink([L1 L2],'name','twoR');
twolink.gravity = [0 -g 0];

% Posture (Symbols are substituted into test points)
q  = [pi/6, pi/4];
qd = [0.3, -0.2];

% MCG calculating by RTB 10
M_rtb = twolink.inertia(q);
C_rtb = twolink.coriolis(q, qd);
G_rtb = twolink.gravload(q).';

% Display RTB 10 MCG numerical results
disp('M(q) ='); disp(M_rtb);
disp('C(q,qd) ='); disp(C_rtb);
disp('G(q) ='); disp(G_rtb);

