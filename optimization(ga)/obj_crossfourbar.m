function ObjV = obj_crossfourbar(Chrom)

%load required data, data for the target curve
load('knee2.mat','y','rp');
load('icr_geometric_method.mat','icr_points');

geo_icr = icr_points;
geo_icr = geo_icr(~any(isnan(geo_icr),2),:);% removes the rows containing Nan

% i want to scale the mechansim for the prototype,
scale_factor = 10;

geo_icr = scale_factor * geo_icr;

geo_centered = geo_icr - geo_icr(1,:);% it shifts each curve so that the curve starts at (0,0)

% Input motion
q1 = y(:,1);


% Fixed parameter
l2 = rp.l2 * 1000;   % m to mm
l1 = rp.l1 * 1000; 

% Number of candidate mechanisms
N = size(Chrom,1);

% Store objective values
ObjV = zeros(N,1);

% to loop through the candidates of the optimization
for k = 1:N
     % Candidate parameters
    ldc   = Chrom(k,1);          % mm
    lda   = Chrom(k,2);          % mm
    lab   = Chrom(k,3);          % mm
    lcb   = Chrom(k,4);          % mm
    alpha = deg2rad(Chrom(k,5)); % rad
    beta  = deg2rad(Chrom(k,6)); % rad
    
    ICR = nan(length(q1),2);

  
    penalty = 0;
    % Ratio bound: lab and lcb should remain similar

    K_ab_cb = 100;

    r_ab_cb = lab/lcb;

    if r_ab_cb < 0.7 || r_ab_cb > 1.3
        penalty = penalty + K_ab_cb*(abs(r_ab_cb - 1))^2;
    end

   
    

    % to loop through the input actuation
    for i = 1:length(q1)

        % here i again solve for the passive angles for each iteration
        [qg,flag] = solv_qg_opt(q1(i),ldc,lda,lab,lcb,alpha,beta);

        if flag == 1
            penalty = penalty + 1e4;
            % stop and jump to the next iteration
            continue
        end

        qg11 = qg(1);
        qg12 = qg(2);

        % Four-bar points
        Df = [0,l2];
        D = [Df(1,1) + ldc/2*cos(beta), ...
            Df(1,2) - ldc/2*sin(beta)];
        C = [Df(1,1) - ldc/2*cos(beta), ...
            Df(1,2) + ldc/2*sin(beta)];
        B = [C(1,1) + lcb*sin(qg11(1)), ...
            C(1,2) + lcb*cos(qg11(1))];

        A = [D(1,1) + lda*sin(qg12(1)), ...
            D(1,2) + lda*cos(qg12(1))];






        

        % Line AD
        a1 = D(2) - A(2);
        b1 = A(1) - D(1);
        c1 = a1*A(1) + b1*A(2);

        % Line BC
        a2 = C(2) - B(2);
        b2 = B(1) - C(1);
        c2 = a2*B(1) + b2*B(2);

        detM = a1*b2 - a2*b1;

        if abs(detM) < 1e-12
            penalty = penalty + 1e4;
            continue
        end

        % ICR point
        x_icr = (c1*b2 - c2*b1)/detM;
        y_icr = (a1*c2 - a2*c1)/detM;

        

        ICR(i,:) = [x_icr,y_icr];

    end

    % Remove invalid ICR points
    ICR = ICR(~any(isnan(ICR),2),:);
    % Reject if the points are less than the desired
    if size(ICR,1) < 10
        ObjV(k) = 1e9;
        continue
    end

    % centering the fourbar
    fourbar_centered = ICR - ICR(1,:);

    % contour error concept
    Ddist = pdist2(fourbar_centered,geo_centered);

    min_fourbar_to_geo = min(Ddist,[],2);
    min_geo_to_fourbar = min(Ddist,[],1);

    contour_error = mean([min_fourbar_to_geo.^2; ...
                          min_geo_to_fourbar'.^2]);

    contour_rmse = sqrt(contour_error);
  

    

    %final objective
    fprintf('Candidate %d | Contour = %.4f | Penalty = %.4f\n', ...
        k, contour_rmse, penalty)


    ObjV(k) = contour_rmse  + penalty;


    

end
end



