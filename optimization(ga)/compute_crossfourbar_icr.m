function ICR = compute_crossfourbar_icr(params,q1,l2)

ldc   = params(1);
lda   = params(2);
lab   = params(3);
lcb   = params(4);
alpha = deg2rad(params(5));
beta  = deg2rad(params(6));

ICR = nan(length(q1),2);

for i = 1:length(q1)

    [qg,flag] = solv_qg_opt(q1(i),ldc,lda,lab,lcb,alpha,beta);

    if flag == 1
        continue
    end

    qg11 = qg(1);
    qg12 = qg(2);

    Df = [0,l2];

    D = [Df(1,1) + ldc/2*cos(beta), ...
        Df(1,2) - ldc/2*sin(beta)];
    C = [Df(1,1) - ldc/2*cos(beta), ...
        Df(1,2) + ldc/2*sin(beta)];
    B = [C(1,1) + lcb*sin(qg11(1)), ...
        C(1,2) + lcb*cos(qg11(1))];

    A = [D(1,1) + lda*sin(qg12(1)), ...
        D(1,2) + lda*cos(qg12(1))];

    a1 = D(2) - A(2);
    b1 = A(1) - D(1);
    c1 = a1*A(1) + b1*A(2);

    a2 = C(2) - B(2);
    b2 = B(1) - C(1);
    c2 = a2*B(1) + b2*B(2);

    detM = a1*b2 - a2*b1;

    if abs(detM) > 1e-12
        ICR(i,1) = (c1*b2 - c2*b1)/detM;
        ICR(i,2) = (a1*c2 - a2*c1)/detM;
    end

end

ICR = ICR(~any(isnan(ICR),2),:);

end