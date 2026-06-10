%Calcul du mod�le dynamique inverse d'un robot biped plan avec glissement
%du genou poss�dant des pieds et des bras
clear all
clc
syms q1 q2 qg11 qg12 %coordonn�e absolue
syms q1dot q2dot  qg11dot qg12dot %vitesse absolue
syms q1ddot q2ddot qg11ddot qg12ddot %acceleration absolue
syms l1 l2 s1 s2 s11 s12 %longueur des segments et positions des centres de masses sb=position de l'�paules par rapport � la hanche
syms m1 m2 m11 m12 I1 I2 I11 I12 g
syms ldc lda lab lcb alpha beta

%syms gam1 gam2 gam3 gam4 gam5 gam6 gam7 gam8 gam9 gam10 k1 k2 alpha1_0 alpha2_0
%param�tres du genoux � 4 barres 

X=[q1;qg11;qg12];
Xdot=[q1dot;qg11dot;qg12dot];
Xddot=[q1ddot;qg11ddot;qg12ddot];
%qp1 = 0;
%Position des centres de masse
P2 = [0; s2];
P11 = [-ldc/2*cos(beta) + lcb/2*sin(qg11);
       l2 + ldc/2*sin(beta) + lcb/2*cos(qg11)];
P12 = [ldc/2*cos(beta) + lda/2*sin(qg12);
       l2 - ldc/2*sin(beta) + lda/2*cos(qg12)];
P1 = [ldc/2*cos(beta) + lda*sin(qg12) + lab/2*cos(q1+alpha) + s1*sin(q1);
      l2 - ldc/2*sin(beta) + lda*cos(qg12) - lab/2*sin(q1+alpha) + s1*cos(q1)];
% 

%% calcul de l'energie potentielle U=m*g*h
U=m1*g*P1(2)+m2*g*P2(2)+m11*g*P11(2)+m12*g*P12(2);
U=(U);

% deltad(n,3)-deltad(n,1)+deltad(n,8);
% % deltad(n,3)+deltad(n,5)-deltad(n,1)+deltad(n,10)
% alpha1 = -q2 + qg12;
% alpha1_0;
% 
% alpha2 = -q3 + q22;
% alpha2_0;
% 
% U1 = k1/2 * (alpha1 - alpha1_0)^2;
% U2 = k2/2 * (alpha2 - alpha2_0)^2;

%% calcul de l'�nergie cin�tique E=1/2*m*v�+1/2*I*w�
w1=q1dot;%w2=q2dot%;
w11=qg11dot;w12=qg12dot;
v1=jacobian(P1,X)*Xdot;
v2=jacobian(P2,X)*Xdot;
v11=jacobian(P11,X)*Xdot;
v12=jacobian(P12,X)*Xdot;

% 
% 
E1=((1/2)*(m1*v1.'*v1+I1*w1.'*w1));
E2=((1/2)*(m2*v2.'*v2));
Eg11=((1/2)*(m11*v11.'*v11+I11*w11.'*w11));
Eg12=((1/2)*(m12*v12.'*v12+I12*w12.'*w12));

E=(E1+E2+Eg11+Eg12);

% 
%% modele dynamique inverse A(q)qpp + C(q,qp)qp + Q(q)=D*gamma
%effet de la gravit�
Q=(jacobian(U,X).');
% Q_ressort=(jacobian(U1+U2,X).');
%effets inertiels E=1/2*qp'*A*qp
% A=(jacobian(E,Xd).');
% A=(jacobian(A,Xd));

A=(jacobian(jacobian(E,Xdot),Xdot));
% %effets centrifuge et coriollis 
C=jacobian(E,Xdot);
C=jacobian(C,X);
C=C*Xdot-jacobian(E,X).';

% syms C_test 
% n=max(size(X));
% for k=1:n
%    for j=1:n
%       C_test(k,j)=0*g;
%       for i=1:n
%          C_test(k,j)=C_test(k,j)+(1/2)*(diff(A(k,j),X(i))+diff(A(k,i),X(j))-diff(A(i,j),X(k)))*Xdot(i);
%       end
%    end
% end
% 
%simplify(C_test*Xdot-C)
save dyn_mod
fcn_name = 'dyn_mod';
generate_model_fixlength1;
% 
% % J2 = [ 0, 0, -la*sin(q1), 0, 0,           0, 0, -lb*cos(qg11), ld*cos(qg12),             0,            0;
% %  0, 0,  la*cos(q1), 0, 0,           0, 0, -lb*sin(qg11), ld*sin(qg12),             0,            0;
% %  0, 0,           0, 0, 0, -la*sin(q4), 0,             0,            0, -lb*cos(q21), ld*cos(q22);
% %  0, 0,           0, 0, 0,  la*cos(q4), 0,             0,            0, -lb*sin(q21), ld*sin(q22)];
% % 
% % D_gam=zeros(11,6);
% % D_gam(1,1)=-1;
% % D_gam(2,2)=-1;
% % D_gam(3,1)=1;
% % D_gam(4,3)=-1;
% % D_gam(4,4)=-1;
% % D_gam(5,5)=-1;
% % D_gam(5,6)=-1;
% % D_gam(6,2)=1;
% % D_gam(7,4)=1;
% % D_gam(7,5)=1;
% % D_gam(9,3)=1;
% % D_gam(11,6)=1;
% % %J2 = -J2;
% % 
% % D=[D_gam,J2.'];
% % Gam=[gam1;gam2;gam3;gam4;gam5;gam6;gam7;gam8;gam9;gam10];
% % S=inv(D(2:end,:))*Gam;
% % 
% % % xh=-l4*sin(q4)-la/2*cos(q4)+le*cos(beta2)-ld*sin(q22)-l3*sin(q3);
% % % zh=l4*cos(q4)-la/2*sin(q4)-le*sin(beta2)+ld*cos(q22)+l3*cos(q3);
% % % 
% % % xhd=jacobian(xh,X)*Xd;
% % % zhd=jacobian(zh,X)*Xd;
% % 
% 
% Pointe = [xh+l3*sin(q3)-le*cos(beta2)+ld*sin(q22)+la/2*cos(q4)+l4*sin(q4)+ Hp * sin(qp2) + (Lp-lp) * cos(qp2) , zh-l3*cos(q3)+le*sin(beta2)-ld*cos(q22)+la/2*sin(q4)-l4*cos(q4)- Hp * cos(qp2) + (Lp-lp) * sin(qp2)];
% Talon = [xh+l3*sin(q3)-le*cos(beta2)+ld*sin(q22)+la/2*cos(q4)+l4*sin(q4) + Hp * sin(qp2) - lp * cos(qp2) , zh-l3*cos(q3)+le*sin(beta2)-ld*cos(q22)+la/2*sin(q4)-l4*cos(q4)- Hp * cos(qp2) - lp * sin(qp2)];
% 
% 
% %contact pointe talon
% F(1,1) = lp * cos(qp1) - Hp * sin(qp1) -l1*sin(q1)-la/2*cos(q1)+le*cos(beta1)-ld*sin(qg12)-l2*sin(q2) + l3*sin(q3)-le*cos(beta2)+ld*sin(q22)+la/2*cos(q4)+l4*sin(q4)+ Hp * sin(qp2) + (Lp-lp) * cos(qp2) -d; 
% F(2,1) = lp * sin(qp1) + Hp * cos(qp1) + l1*cos(q1)-la/2*sin(q1)-le*sin(beta1)+ld*cos(qg12)+l2*cos(q2) - l3*cos(q3)+le*sin(beta2)-ld*cos(q22)+la/2*sin(q4)-l4*cos(q4)- Hp * cos(qp2) + (Lp-lp) * sin(qp2);
% 
% G = [ (m1*P1(1)+m2*P2(1)+m3*P3(1)+m4*P4(1)+m5*P5(1)+mg11*Pg11(1)+mg12*Pg12(1)+mg21*Pg21(1)+mg22*Pg22(1)+mp1*Pied1(1)+mp2*Pied2(1))/(m1+m2+m3+m4+m5+mg11+mg12+mg21+mg22+mp1+mp2);...
%       (m1*P1(2)+m2*P2(2)+m3*P3(2)+m4*P4(2)+m5*P5(2)+mg11*Pg11(2)+mg12*Pg12(2)+mg21*Pg21(2)+mg22*Pg22(2)+mp1*Pied1(2)+mp2*Pied2(2))/(m1+m2+m3+m4+m5+mg11+mg12+mg21+mg22+mp1+mp2)];
% vG = jacobian(G,X)*Xd;
% Gppx=Xd.'*jacobian(jacobian(G(1),X),X)*Xd+jacobian(G(1),X)*Xdd;
% Gppz=Xd.'*jacobian(jacobian(G(2),X),X)*Xd+jacobian(G(2),X)*Xdd;
% Gpp=[Gppx;Gppz];
% 
% %% calcul du moment cinétique
% 
% Jg = [ 0, 0, (la*cos(q1 - qg12))/(lb*sin(qg11 - qg12)), (lc*sin(alpha + q2 - qg12))/(lb*sin(qg11 - qg12)),                                                 0,                                         0, 0;
%  0, 0, (la*cos(q1 - qg11))/(ld*sin(qg11 - qg12)), (lc*sin(alpha + q2 - qg11))/(ld*sin(qg11 - qg12)),                                                 0,                                         0, 0;
%  0, 0,                                         0,                                                 0, (lc*sin(alpha + q3 - q22))/(lb*sin(q21 - q22)), (la*cos(q4 - q22))/(lb*sin(q21 - q22)), 0;
%  0, 0,                                         0,                                                 0, (lc*sin(alpha + q3 - q21))/(ld*sin(q21 - q22)), (la*cos(q4 - q21))/(ld*sin(q21 - q22)), 0];
% 
% qrd = [qp1d;qp2d;q1d;q2d;q3d;q4d;q5d];
% qd = Jg * qrd;
% qg11d = qd(1);qg12d = qd(2);q21d = qd(3);q22d = qd(1);
% w1=q1d;w2=q2d;w3=q3d;w4=q4d;w5=q5d;wg11=qg11d;wg12=qg12d;wg21=q21d;wg22=q22d;wp1=qp1d;wp2=qp2d;
% Xd = [qrd;qd];
% v1=jacobian(P1,X)*Xd;
% v2=jacobian(P2,X)*Xd;
% v3=jacobian(P3,X)*Xd;
% v4=jacobian(P4,X)*Xd;
% v5=jacobian(P5,X)*Xd;
% vg11=jacobian(Pg11,X)*Xd;
% vg12=jacobian(Pg12,X)*Xd;
% vg21=jacobian(Pg21,X)*Xd;
% vg22=jacobian(Pg22,X)*Xd;
% vpied1=jacobian(Pied1,X)*Xd;
% vpied2=jacobian(Pied2,X)*Xd;
% 
% 
% sigma1 = m1*(P1(1)*v1(2)-P1(2)*v1(1)) + I1*w1;
% sigma2 = m2*(P2(1)*v2(2)-P2(2)*v2(1)) + I2*w2;
% sigma3 = m3*(P3(1)*v3(2)-P3(2)*v3(1)) + I3*w3;
% sigma4 = m4*(P4(1)*v4(2)-P4(2)*v4(1)) + I4*w4;
% sigma5 = m5*(P5(1)*v5(2)-P5(2)*v5(1)) + I5*w5;
% sigmag11 = mg11*(Pg11(1)*vg11(2)-Pg11(2)*vg11(1)) + Ig11*wg11;
% sigmag12 = mg12*(Pg12(1)*vg12(2)-Pg12(2)*vg12(1)) + Ig12*wg12;
% sigmag21 = mg21*(Pg21(1)*vg21(2)-Pg21(2)*vg21(1)) + Ig21*wg21;
% sigmag22 = mg22*(Pg22(1)*vg22(2)-Pg22(2)*vg22(1)) + Ig22*wg22;
% sigmapied1 = mp1*(Pied1(1)*vpied1(2)-Pied1(2)*vpied1(1)) + Ip1*wp1;
% sigmapied2 = mp2*(Pied2(1)*vpied2(2)-Pied2(2)*vpied2(1)) + Ip2*wp2;
% 
% sigma = sigma1 + sigma2 + sigma3 + sigma4 + sigma5 + sigmag11 + sigmag12 + sigmag21 + sigmag22 + sigmapied1 + sigmapied2;
% 
% M1 = jacobian(sigma,qrd);
% % M1 = jacobian(sigma,Xd);
% 
% 
% 
% 
% dM1dq = jacobian(M1,X(1:7));
% dM1dq = jacobian(M1,X(8:11));

