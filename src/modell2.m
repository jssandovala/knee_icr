function dy = modell2(t,enter)
global rp

q1 = enter(1);
qg11 = enter(2);
qg12 = enter(3);
q1dot = enter(4);
qg11dot = enter(5);
qg12dot = enter(6);


Xdot = [q1dot;qg11dot;qg12dot];
l1 = rp.l1;
l2 = rp.l2;
ldc = rp.ldc;
lda = rp.lda;
lab = rp.lab;
lcb = rp.lcb;
s1 = rp.s1;
s2 = rp.s2;
m1 = rp.m1;
m2 = rp.m2;
I1 = rp.I1;
I2 = rp.I2;
m11 = rp.m11;
m12 = rp.m12;
I11 = rp.I11;
I12 = rp.I12;
g = rp.g;
alpha = rp.alpha;
beta  = rp.beta;


A=zeros(3,3);

A(1,1)=I1 + m1*((lab*cos(alpha + q1))/2 + s1*sin(q1))^2 + m1* ...
         ((lab*sin(alpha + q1))/2 - s1*cos(q1))^2;
A(1,3)=lda*m1*sin(qg12)*((lab*cos(alpha + q1))/2 + s1*sin(q1)) - ...
          lda*m1*cos(qg12)*((lab*sin(alpha + q1))/2 - s1*cos(q1));
A(2,2)=I11 + (lcb^2*m11*cos(qg11)^2)/4 + (lcb^2*m11* ...
         sin(qg11)^2)/4;
A(3,1)=lda*m1*sin(qg12)*((lab*cos(alpha + q1))/2 + s1*sin(q1)) - ...
          lda*m1*cos(qg12)*((lab*sin(alpha + q1))/2 - s1*cos(q1));
A(3,3)=I12 + lda^2*m1*cos(qg12)^2 + (lda^2*m12*cos(qg12)^2)/4 + ...
          lda^2*m1*sin(qg12)^2 + (lda^2*m12*sin(qg12)^2)/4;






C=zeros(3,1);

C(1,1)=qg12dot*(lda*m1*qg12dot*sin(qg12)*((lab*sin(alpha + ...
          q1))/2 - s1*cos(q1)) + lda*m1*qg12dot*cos(qg12)*((lab* ...
         cos(alpha + q1))/2 + s1*sin(q1))) - q1dot*(m1*((lab*sin(alpha + ...
          q1))/2 - s1*cos(q1))*(q1dot*((lab*cos(alpha + q1))/2 + s1* ...
         sin(q1)) + lda*qg12dot*sin(qg12)) - m1*((lab*cos(alpha + q1))/2 + ...
          s1*sin(q1))*(q1dot*((lab*sin(alpha + q1))/2 - s1*cos(q1)) - lda* ...
         qg12dot*cos(qg12))) - m1*q1dot*((lab*cos(alpha + q1))/2 + s1* ...
         sin(q1))*(q1dot*((lab*sin(alpha + q1))/2 - s1*cos(q1)) - lda* ...
         qg12dot*cos(qg12)) + m1*q1dot*((lab*sin(alpha + q1))/2 - s1* ...
         cos(q1))*(q1dot*((lab*cos(alpha + q1))/2 + s1*sin(q1)) + lda* ...
         qg12dot*sin(qg12));
C(3,1)=qg12dot*(lda*m1*cos(qg12)*(q1dot*((lab*cos(alpha + ...
          q1))/2 + s1*sin(q1)) + lda*qg12dot*sin(qg12)) + lda*m1* ...
         sin(qg12)*(q1dot*((lab*sin(alpha + q1))/2 - s1*cos(q1)) - lda* ...
         qg12dot*cos(qg12))) - q1dot*(lda*m1*q1dot*sin(qg12)*((lab* ...
         sin(alpha + q1))/2 - s1*cos(q1)) + lda*m1*q1dot*cos(qg12)*((lab* ...
         cos(alpha + q1))/2 + s1*sin(q1))) - lda*m1*qg12dot*cos(qg12)* ...
         (q1dot*((lab*cos(alpha + q1))/2 + s1*sin(q1)) + lda*qg12dot* ...
         sin(qg12)) - lda*m1*qg12dot*sin(qg12)*(q1dot*((lab*sin(alpha + ...
          q1))/2 - s1*cos(q1)) - lda*qg12dot*cos(qg12));







%%
%%
Q=zeros(3,1);

Q(1)=-g*m1*((lab*cos(alpha + q1))/2 + s1*sin(q1));
Q(2)=-(g*lcb*m11*sin(qg11))/2;
Q(3)=- g*lda*m1*sin(qg12) - (g*lda*m12*sin(qg12))/2;



J_knee = [lab*sin(q1+alpha)  lcb*cos(qg11)  -lda*cos(qg12);
    lab*cos(q1+alpha)  -lcb*sin(qg11)  lda*sin(qg12)];



Jdot_knee = [lab*q1dot*cos(q1+alpha), -lcb*qg11dot*sin(qg11), lda*qg12dot*sin(qg12);
             -lab*q1dot*sin(q1 + alpha), -lcb*qg11dot*cos(qg11), lda*qg12dot*cos(qg12)];

A_inertia = [A -J_knee';J_knee zeros(2,2)];

DG = [1 0 0 ;0 0 0 ;0 0 0];

%%sinusoidal torque input to imitate the leg motion 
%{
q0 = -60*pi/180;
Amp = 40*pi/180;
omega = 2*pi*0.5;
zeta = 0.7;
Kp = omega^2 ;
Kd = 2*zeta*omega;

qref = q0 + Amp*sin(omega*t);
qrefdot = Amp*omega*cos(omega*t);
qrefddot = -Amp*omega^2*sin(omega*t); 

%}

q_min = 10*pi/180;
q_max = -70*pi/180;

q_mid = (q_max + q_min)/2;

Amp = (q_max - q_min)/2;

omega = 2*pi*0.5;

zeta = 0.7;

kp = omega^2;
kd= 2*zeta*omega;

qref = q_mid - Amp*cos(omega*t);
qrefdot = Amp*omega*sin(omega*t);
qrefddot = Amp*omega^2*cos(omega*t);


v = qrefddot-kp*(q1 - qref) - kd*(q1dot - qrefdot);
tau = A(1,1)*v + Q(1) +C(1);

B_extended = [-C-Q+DG*[tau;0;0];-Jdot_knee*Xdot];
exit = A_inertia\B_extended;

qddot = exit(1:3);
dy = [q1dot;qg11dot;qg12dot;qddot];