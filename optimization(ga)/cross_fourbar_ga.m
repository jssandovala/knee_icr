clear all
close all
clc

addpath(genpath('\\data-pfe\kv2024\.Bureau\soromo\gaot'))

% Load data needed for plotting
load('knee2.mat')
load('icr_geometric_method.mat')

% in the lines below these are the Genetic algorithm parameters
NVAR = 6;
NIND = 80;
MAXGEN = 200;
GGAP = 0.9;
MUTR = 1/NVAR;

% below i am mentioning the bounds, that i want my parameters to be in, i
% can change it later for obtaining better optimization result
% Bounds: [ldc lda lab lcb alpha beta]
FieldDR = [
     25     75    75    100   -80   -85
     175    300   350   400    80    80
];

% here crtrp, creates initial population of the mechanisms, within the
% bounds that we defined
Chrom = crtrp(NIND,FieldDR);

%we evalute the initial population, it goes through the objective function
ObjV = obj_crossfourbar(Chrom);

gen = 0;
% to loop, so that goes for 50 generations
while gen < MAXGEN
    
    FitnV = ranking(ObjV);% it assigns fitness value based on the error
    SelCh = select('sus',Chrom,FitnV,GGAP);%It selects GGAP×NIND individuals 
    % from Chrom with probability proportional to FitnV
    SelCh = recombin('recdis',SelCh,1);%performs discrete crossover 
    % on selected parents to generate offspring by copying each variable 
    % from one of the parents independently.
    SelCh = mutate('mutbga',SelCh,FieldDR,MUTR);%it randomly changes 
    % some variables (not all), with probability given by MUTR, 
    % while ensuring values remain inside FieldD bounds
    ObjVSel = obj_crossfourbar(SelCh);%the newly generated candidate solutions 
    % are evaluated by the objective function and their resulting 
    % errors/cost values are stored in ObjVSel.
    [Chrom,ObjV] = reins(Chrom,SelCh,1,1,ObjV,ObjVSel);%Insert offspring 
    % (SelCh) back into the population (Chrom) and update the objective values accordingly.
    gen = gen + 1;

    fprintf('Generation %d | Best error = %.4f\n',gen,min(ObjV))

end
%Best result
[best_error,best_index] = min(ObjV);% find the winner
best_params = Chrom(best_index,:);% extract the winner parameters 

disp('Best parameters:')
disp(best_params)

disp('Best error:')
disp(best_error)

% to plot and compare the results
q1 = y(:,1);
l2 = rp.l2 * 1000;

ICR_opt = compute_crossfourbar_icr(best_params,q1,l2);


save('icr_cross_fourbar_optimized.mat', ...
     'ICR_opt', ...
     'best_params', ...
     'best_error')



geo = icr_points;
geo = geo(~any(isnan(geo),2),:);

scale_factor = 10;
geo = scale_factor * geo;

ICR_opt_centered = ICR_opt - ICR_opt(1,:);
geo_centered = geo - geo(1,:);

figure
plot(geo_centered(:,1),geo_centered(:,2),'bo','LineWidth',1.5)
hold on
plot(ICR_opt_centered(:,1),ICR_opt_centered(:,2),'x','LineWidth',2)
grid on
axis equal
xlabel('X_{ICR} (mm)')
ylabel('Y_{ICR} (mm)')
legend('Geometric ICR','Optimized Four-bar ICR')
title('Optimized Four-Bar ICR vs Geometric ICR')
