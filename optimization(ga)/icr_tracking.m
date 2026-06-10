close all 
load knee2
global rp

lab=rp.lab;
lcb=rp.lcb;
ldc=rp.ldc;
lda=rp.lda;
l1=rp.l1;
l2=rp.l2;

alpha = rp.alpha;
beta  = rp.beta;

q1 = y(:,1);
qg11 = y(:,2);
qg12 = y(:,3);

N = length(q1);

ICR = nan(N,2);

for i =1:N 
    
    H = [0,0];
    Hanche = [H(1,1),H(1,2)];
    Df=[H(1,1),H(1,2)+l2];

    D=[Df(1,1)+ldc/2*cos(beta), Df(1,2)-ldc/2*sin(beta)];
    C=[Df(1,1)-ldc/2*cos(beta), Df(1,2)+ldc/2*sin(beta)];

    B=[C(1,1)+lcb*sin(qg11(i)),C(1,2)+lcb*cos(qg11(i))];
    A=[D(1,1)+lda*sin(qg12(i)),D(1,2)+lda*cos(qg12(i))];

    %position de l'extrêmité distale du fémur (genou) 
    Pt=[A(1,1)+lab/2*cos(q1(i)+alpha),A(1,2)-lab/2*sin(q1(i)+alpha)];

    %position de l'extrêmité distale du tibia (cheville)
    Dt=[Pt(1,1)+l1*sin(q1(i)),Pt(1,2)+l1*cos(q1(i))];
    
    % Line AD : a1*x + b1*y = c1
    a1 = D(2) - A(2);
    b1 = A(1) - D(1);
    c1 = a1*A(1) + b1*A(2);

    % Line BC : a2*x + b2*y = c2
    a2 = C(2) - B(2);
    b2 = B(1) - C(1);
    c2 = a2*B(1) + b2*B(2);

    % Determinant
    detM = a1*b2 - a2*b1;

    if abs(detM) < 1e-12
         % Parallel lines → no ICR
        ICR(i,:) = [NaN, NaN];
    else
        x_icr = (c1*b2 - c2*b1)/detM;
        y_icr = (a1*c2 - a2*c1)/detM;
        ICR(i,:) = [x_icr, y_icr];
    end
end

ICR = ICR(~any(isnan(ICR),2),:);

figure
plot(ICR(:,1), ICR(:,2), 'LineWidth', 1.5)
grid on
axis equal
xlabel('x')
ylabel('y')
title('ICR trajectory')