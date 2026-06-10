function [qg,flag] = solv_qg1(q1)
global rp

la = rp.lab;
lb = rp.lcb;
lc = rp.ldc;
ld = rp.lda;

alpha = rp.alpha;
beta  = rp.beta;

flag = 0;

w = lb;
x = ld;

z1 = -la*sin(q1 + alpha)  - lc*sin(beta);
z2 = la*cos(q1 + alpha) + lc*cos(beta);

B1 = 2*z2*x;
B2 = 2*z1*x;

B3 = w^2-x^2-z1^2-z2^2;

e = -1;

sinqg12 = (B1*B3 + e*B2* sqrt(max(B1^2 + B2^2 - B3^2,0)))/(B1^2+B2^2);
cosqg12 = (B2*B3 - e*B1* sqrt(max(B1^2 + B2^2 - B3^2,0)))/(B1^2+B2^2);

if max(B1^2 + B2^2 - B3^2,0) == 0
    flag = 1;
end

qg12 = atan2(sinqg12,cosqg12);

qg11 = atan2((x*sin(qg12)+z2),(x*cos(qg12)+z1));

qg = [qg11;qg12];

end