clear all
close all

global D C G  B J_knee 
global rp
global q1_i q2_i qg11_i qg12_i
global q1dot_i q2dot_i qg11dot_i qg12dot_i
global q1_f q2_f qg11_f qg12_f
global q1dot_f q2dot_f qg11dot_f qg12dot_f  


rp.l1 = 0.392;
rp.l2 = 0.392;

%rp.ldc = 0.015;
%rp.lda = 0.025;
%rp.lab = 0.029;
%rp.lcb = 0.035;


rp.ldc = 175.000/1000;
rp.lda = 196.3151/1000;
rp.lab = 163.1536/1000;
rp.lcb = 153.2926/1000;


%Best parameters:
%  174.6138  256.1664  214.4171  164.9403  -22.8600  -85.0000

%Best error:
%    3.3547

rp.alpha = -54.3571*pi/180;
rp.beta  = -85.000*pi/180;

rp.s1 = 0.169;
rp.s2 = 0.169;
rp.s11 = rp.ldc/2;
rp.g12 = rp.lda/2;

rp.m1 = 2.188;
rp.m2 = 5.025;
rp.I1 = 0.028;
rp.I2 = 0.066;
rp.m11 = 0.1;
rp.m12 = 0.08;
rp.I11 = 0.0011;
rp.I12 = 0.001;
rp.g = 9.81;

q1_i = 1*pi/180;

[qg,flag] = solv_qg1(q1_i);

qg11_i = qg(1)
qg12_i = qg(2)

q1dot_i = 0;

qgdot = sol_qg_dot1(q1_i,qg11_i,qg12_i,q1dot_i);

qg11dot_i = qgdot(1);
qg12dot_i = qgdot(2);

T = [0 20.0];

Y0 = [q1_i; qg11_i; qg12_i; q1dot_i; qg11dot_i; qg12dot_i];

opts = odeset('RelTol',1e-8,'AbsTol',1e-10);
[t,y] = ode45(@modell2,T,Y0,opts);

x = y(:,1);
x1 = y(:,4);

figure
plot(t,x)
grid on
xlabel('time')
ylabel('q1')

figure
plot(t,x1)
grid on
xlabel('time')
ylabel('q1dot')

save knee2