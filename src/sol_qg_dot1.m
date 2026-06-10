function qgdot = sol_qg_dot1(q1,qg11,qg12,q1dot)
global rp

lab = rp.lab;
ldc = rp.ldc;
lcb = rp.lcb;
lda = rp.lda;

alpha = rp.alpha;
beta  = rp.beta;

J_knee = [lab*sin(q1+alpha)  lcb*cos(qg11)  -lda*cos(qg12);
    lab*cos(q1+alpha)  -lcb*sin(qg11)  lda*sin(qg12)];

qgdot = -J_knee(:,2:3)\(J_knee(:,1)*q1dot);

end