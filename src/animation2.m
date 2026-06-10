%% 
close all
%ANIMATION
%Ce programme permet l'animation en simple et double appui. On definit
%temps de configuration immobile. 
%  writerObj = VideoWriter('film6');
%   writerObj.Quality = 100;
%   writerObj.FrameRate = 10; %vitesse de lecture de la vidéo.
%   open(writerObj);     
%  set(gca,'nextplot','replacechildren','Visible','off');
load knee2
global rp
hold off
%% 
lab=rp.lab;
lcb=rp.lcb;
ldc=rp.ldc;
lda=rp.lda;
l1=rp.l1;
l2=rp.l2;
alpha = rp.alpha;
beta = rp.beta;
%figure('Name','anim','NumberTitle','off')

n=max(size(y(:,1)));
q1 = y(:,1);

qg11 = y(:,2);
qg12 = y(:,3);
  Dnb = max(size(q1));
% x_g=pos_g(:,1);
% y_g=pos_g(:,2);
S=1.4; Ds=S;
L3 = 0.63;
R=0;

S=1.4; Ds=S;
L3 = 0.63;
R=0;
xmin=-0.5; xmax=0.5;	
ymin=-0.1; ymax=0.8; 				
%%
%position de la hanche
H=zeros(Dnb,Dnb);
set(gca,'DrawMode','fast')
set(gcf,'Renderer','zbuffer')
%% Jambe1
%position de l'extrrêmité distale du fémur (genou) correspond au point E
%alpha=40*pi/180; % angle d'insertion

Hanche = [H(1,1),H(1,2)];
Df=[H(1,1),H(1,2)+l2];
D = [Df(1,1) + ldc/2*cos(beta), ...
     Df(1,2) - ldc/2*sin(beta)];
C = [Df(1,1) - ldc/2*cos(beta), ...
     Df(1,2) + ldc/2*sin(beta)];
B = [C(1,1) + lcb*sin(qg11(1)), ...
     C(1,2) + lcb*cos(qg11(1))];

A = [D(1,1) + lda*sin(qg12(1)), ...
     D(1,2) + lda*cos(qg12(1))];
%position de l'extrêmité distale du fémur (genou) 
%Pt=[A(1,1)+lab/2*cos(q1(1)),A(1,2)-lab/2*sin(q1(1))];
%position de l'extrêmité distale du tibia (cheville)
%Dt=[Pt(1,1)+l1*sin(q1(1)),Pt(1,2)+l1*cos(q1(1))];
Pt = [A(1,1) + lab/2*cos(q1(1)+alpha), ...
      A(1,2) - lab/2*sin(q1(1)+alpha)];

Dt = [Pt(1,1) + l1*sin(q1(1)), ...
      Pt(1,2) + l1*cos(q1(1))];

%% Jambe2

Femx=[Hanche(1),Df(1)];
Femy=[Hanche(2),Df(2)];

ABx=[A(1),B(1)];
ABy=[A(2),B(2)];

BCx=[B(1),C(1)];
BCy=[B(2),C(2)];

CDx=[C(1),D(1)];
CDy=[C(2),D(2)];

BCx=[B(1),C(1)];
BCy=[B(2),C(2)];

ADx=[A(1),D(1)];
ADy=[A(2),D(2)];

PtDtx=[Pt(1),Dt(1)];
PtDty=[Pt(2),Dt(2)];

Ax = A(1);
Ay = A(2);
Bx = B(1);
By = B(2);
Cx = C(1);
Cy = C(2);
Dx = D(1);
Dy = D(2);
Dfx = Df(1);
Dfy = Df(2);
Ptx = Pt(1);
Pty = Pt(2);
solx=[xmin,xmax];
soly=[0,0];
 h_fig=plot(solx,soly,'-k',Femx,Femy,'b',ABx,ABy,'b',CDx,CDy,'g',BCx,BCy,'m',...
    ADx,ADy,'k',Dfx,Dfy,'go',PtDtx,PtDty,'m',Ax,Ay,'ro',Bx,By,'ko',Cx,Cy,'ko',Dx,Dy,'ro',Ptx,Pty,'go');
 axis equal
 axis([xmin,xmax,ymin,ymax])
%axis square
%axis([0,0.5,0.4,0.6])
%axis off
hold on

h_alpha_arc = plot(nan,nan,'r','LineWidth',1.5);
h_beta_arc  = plot(nan,nan,'c','LineWidth',1.5);



Lperp = 0.12;

h_tib_perp = plot(nan,nan,'--r','LineWidth',1.5);
h_fem_perp = plot(nan,nan,'--c','LineWidth',1.5);

h_alpha_text = text(nan,nan,'','Color','r','FontSize',10);
h_beta_text  = text(nan,nan,'','Color','c','FontSize',10);






%plot(xcheville,traj_pieD,'r')
set(h_fig,'LineWidth',1)
%position de l'extrï¿½mitï¿½ distale du fï¿½mur (genou) correspond au point E
%position de l'extrï¿½mitï¿½ distale du fï¿½mur (genou) correspond au point E
Df=[H(:,1),H(:,2)+l2];
D = [Df(:,1) + ldc/2*cos(beta), ...
     Df(:,2) - ldc/2*sin(beta)];

C = [Df(:,1) - ldc/2*cos(beta), ...
     Df(:,2) + ldc/2*sin(beta)];

B = [C(:,1) + lcb*sin(qg11), ...
     C(:,2) + lcb*cos(qg11)];

A = [D(:,1) + lda*sin(qg12), ...
     D(:,2) + lda*cos(qg12)];

Pt = [A(:,1) + lab/2*cos(q1+alpha), ...
      A(:,2) - lab/2*sin(q1+alpha)];


Dt = [Pt(:,1) + l1*sin(q1), ...
      Pt(:,2) + l1*cos(q1)];
   ST=1;
   for j=1:ST:Dnb
Femx=[H(j,1),Df(j,1)];
Femy=[H(j,2),Df(j,2)];
ABx=[A(j,1),B(j,1)];
ABy=[A(j,2),B(j,2)];
BCx=[B(j,1),C(j,1)];
BCy=[B(j,2),C(j,2)];
CDx=[C(j,1),D(j,1)];
CDy=[C(j,2),D(j,2)];
ADx=[A(j,1),D(j,1)];
ADy=[A(j,2),D(j,2)];
PtDtx=[Pt(j,1),Dt(j,1)];
PtDty=[Pt(j,2),Dt(j,2)];
Ax = A(j,1);
Ay = A(j,2);
Bx = B(j,1);
By = B(j,2);
Cx = C(j,1);
Cy = C(j,2);
Dx = D(j,1);
Dy = D(j,2);
Dfx = Df(j,1);
Dfy = Df(j,2);
Ptx = Pt(j,1);
Pty = Pt(j,2);
%h_fig=plot(solx,soly,'-k',Femx,Femy,'b',ABx,ABy,'b',BCx,BCy,'m',CDx,CDy,'g',...
  %  ADx,ADy,'k',Dfx,Dfy,'go',PtDtx,PtDty,'m',Ax,Ay,'ko',Bx,By,'ko',Cx,Cy,'ko',Dx,Dy,'ro',Ptx,Pty,'go');

   set(h_fig(1),'XData',solx,'YData',soly)
   set(h_fig(2),'XData',Femx,'YData',Femy)
   set(h_fig(3),'XData',ABx,'YData',ABy) 
   set(h_fig(4),'XData',CDx,'YData',CDy)
   set(h_fig(5),'XData',BCx,'YData',BCy)
   set(h_fig(6),'XData',ADx,'YData',ADy)
   set(h_fig(7),'XData',Dfx,'YData',Dfy)
   set(h_fig(8),'XData',PtDtx,'YData',PtDty)
   set(h_fig(9),'XData',Ax,'YData',Ay)
   set(h_fig(10),'XData',Bx,'YData',By)
   set(h_fig(11),'XData',Cx,'YData',Cy)
   set(h_fig(12),'XData',Dx,'YData',Dy)
   set(h_fig(13),'XData',Ptx,'YData',Pty)

   

   % ==========================================
   % Perpendicular to tibia through Pt
   % ==========================================
   v_tibia = [Dt(j,1)-Pt(j,1), Dt(j,2)-Pt(j,2)];
   v_tibia = v_tibia/norm(v_tibia);

   n_tibia = [-v_tibia(2), v_tibia(1)];

   TibPerp_x = [Pt(j,1)-Lperp*n_tibia(1), ...
             Pt(j,1)+Lperp*n_tibia(1)];

   TibPerp_y = [Pt(j,2)-Lperp*n_tibia(2), ...
             Pt(j,2)+Lperp*n_tibia(2)];

   % ==========================================
   % Perpendicular to femur through Df
   % ==========================================
   v_femur = [Df(j,1)-H(j,1), ...
           Df(j,2)-H(j,2)];

   v_femur = v_femur/norm(v_femur);

   n_femur = [-v_femur(2), v_femur(1)];

   FemPerp_x = [Df(j,1)-Lperp*n_femur(1), ...
             Df(j,1)+Lperp*n_femur(1)];

   FemPerp_y = [Df(j,2)-Lperp*n_femur(2), ...
             Df(j,2)+Lperp*n_femur(2)];

   set(h_tib_perp,'XData',TibPerp_x,'YData',TibPerp_y)
   set(h_fem_perp,'XData',FemPerp_x,'YData',FemPerp_y)

   set(h_alpha_text,...
    'Position',[Pt(j,1)+0.02 Pt(j,2)+0.02 0],...
    'String','\alpha')

   set(h_beta_text,...
    'Position',[Df(j,1)+0.02 Df(j,2)+0.02 0],...
    'String','\beta')


   % alpha arc from tibia perpendicular

    ang_start = atan2(-n_tibia(2), -n_tibia(1));
    ang_end   = ang_start - alpha;

    theta = linspace(ang_start, ang_end, 30);

    r_arc = 0.04;

    alpha_arc_x = Pt(j,1) + r_arc*cos(theta);
    alpha_arc_y = Pt(j,2) + r_arc*sin(theta);

    set(h_alpha_arc,'XData',alpha_arc_x,'YData',alpha_arc_y)

   % beta arc fixed from old-model beta definition
    ang_start = 0;        % right side of femur perpendicular
    ang_end   = -beta;    % use fixed beta, not moving vectors

    theta = linspace(ang_start, ang_end, 30);

    r_arc = 0.04;
    beta_arc_x = Df(j,1) + r_arc*cos(theta);
    beta_arc_y = Df(j,2) + r_arc*sin(theta);

    set(h_beta_arc,'XData',beta_arc_x,'YData',beta_arc_y)

   

   drawnow;
   %J(j)=getframe;
 %drawnow;
%     set(gca,'nextplot','replacechildren','Visible','off');
%    frame = getframe(gca);
%          print (['Figbf',num2str(i),'.jpg'],'-djpeg90');
%          pause(0.01)
%          writeVideo(writerObj,frame);  %pause(4*npas*T/Dnb)
   end
   %movie2avi(J,'video_4barc_h_01_v_06','quality',100,'compression','cinepak','fps',50)