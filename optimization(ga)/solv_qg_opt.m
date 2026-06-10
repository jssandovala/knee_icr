function [qg,flag] = solv_qg_opt(q1,ldc,lda,lab,lcb,alpha,beta)

flag = 0;

la = lab;
lb = lcb;
lc = ldc;
ld = lda;

w = lb;
x = ld;

z1 = -la*sin(q1 + alpha)  - lc*sin(beta);
z2 = la*cos(q1 + alpha) + lc*cos(beta);

B1 = 2*z2*x;
B2 = 2*z1*x;

B3 = w^2 - x^2 - z1^2 - z2^2;

disc = B1^2 + B2^2 - B3^2;

if disc < 0
    flag = 1;
    qg = [NaN; NaN];
    return
end

e = -1;

sinqg12 = (B1*B3 + e*B2*sqrt(disc))/(B1^2 + B2^2);
cosqg12 = (B2*B3 - e*B1*sqrt(disc))/(B1^2 + B2^2);

qg12 = atan2(sinqg12,cosqg12);


qg11 = atan2((x*sin(qg12)+z2),(x*cos(qg12)+z1));

qg = [qg11;qg12];

end