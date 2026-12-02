clear;
clc;
close all;
addpath('../SRC');
%% Stability Tests 

%Parameters
S = 100000;
P = 2500;
delta = 0.04;
T = 20;
x = 30;

% Mortality parameters
mu_const = 0.01;
mu = @(t) mu_const;


% Setting up constant mortality exact solution
a= delta + mu_const;
b= P- mu_const*S;
% Creating exact reserve
V_exact_constant = @(t) -b/a + (S + b/a)*exp(a*(t-T));

%stability conditions
hmax_euler = 2/abs(delta + mu_const);
hmax_RK = 2.7853/abs(delta + mu_const);
hmax_trap = inf;

fprintf('Euler stability bound %.4f years\n', hmax_euler); % 40 years
fprintf('RK4 stability bound: %.4f years\n', hmax_RK); % 55.7 years

%%
%creating timegrid
N_vals = 400:-1:5; 
h_vals = T./N_vals; 
% ^ moving backwards, gradually increasing stepsizes as N decreases

%preallocating error arrays
error_euler = zeros(size(N_vals));
error_RK = zeros(size(N_vals));
error_trap = zeros(size(N_vals));

for i = 1:length(N_vals)
    N = N_vals(i);
    h = -T/N;
    t = linspace(T,0,N+1);

    % Initialize the reserves
    V_euler = zeros(1,N+1);
    V_RK = zeros(1,N+1);
    V_trap = zeros(1,N+1);

    % creating first entry of array as terminal condition
    V_euler(1) = S;
    V_RK(1) = S;
    V_trap(1) = S;

    % Solve using numerical methods backwards
    for n = 1:N
        V_euler(n+1) = my_Euler_thiele(t(n),V_euler(n),h,delta,P,S,mu);
        V_RK(n+1) = my_RK_thiele(t(n),V_RK(n),h,delta,P,S,mu);
        V_trap(n+1) = my_trapezoidal_thiele(t(n),V_trap(n),h,delta,P,S,mu);
    end
    
    %calculate and record exact reserve at time t
    V_exact = V_exact_constant(t);

    %Then find max error for each method across the policy term length
    error_euler(i) = max(abs(V_euler- V_exact));
    error_RK(i) = max(abs(V_RK- V_exact));
    error_trap(i) = max(abs(V_trap- V_exact));
end


%impose tolerance for 'reasonable' reserves
tol = 0.01*S; %we'll say 1% of death benefit

best_h_euler = NaN;
best_h_RK = NaN;
best_h_trap = NaN;

% Find last spot (index) where error is small lower then the tolerance
idx_euler = find(error_euler <= tol,1,'last');
idx_RK = find(error_RK <= tol,1,'last');
idx_trap = find(error_trap <= tol,1,'last');

%Now we find the largest h value before the error exceeds the tolerance
%For all three methods
if isempty(idx_euler) == false
    best_h_euler = max(h_vals(idx_euler));
end
if isempty(idx_RK) == false
    best_h_RK = max(h_vals(idx_RK));
end
if isempty(idx_trap) == false
    best_h_trap = max(h_vals(idx_trap));
end

%Create chart with maximum h, and the intended h bound for each method
%set methods as rows and values as columns 
methods = {'Euler'; 'RK4'; 'Trapezoidal'};
stability_results = table(methods, ...
    [best_h_euler; best_h_RK; best_h_trap], [hmax_euler; hmax_RK; hmax_trap], ...
    'VariableNames', {'Method', 'Largest h before unreasonable reserves', 'Stability bound'});
disp(stability_results);

%%
% Now we will increase mortality behavior so stability bounds are lower
% (aka so we can exceed the bounds later)
mu_inc = 0.5;
increased_mu = @(t) mu_inc;
% Setting up constant mortality exact solution
a= delta + mu_inc;
b= P- mu_inc*S;
% Creating exact reserve
V_exact_constant = @(t) -b/a + (S + b/a)*exp(a*(t-T));

%stability conditions
hmax_euler = 2/abs(delta + mu_inc);
hmax_RK = 2.7853/abs(delta + mu_inc);
hmax_trap = inf;

fprintf('Euler stability bound %.4f years\n', hmax_euler); % 40 years
fprintf('RK4 stability bound: %.4f years\n', hmax_RK); % 55.7 years

%rerun same exp w new mrtality defined 
N_vals = 400:-1:5; 
h_vals = T./N_vals; 
% ^ moving backwards, gradually increasing stepsizes as N decreases

%preallocating error arrays
error_euler = zeros(size(N_vals));
error_RK = zeros(size(N_vals));
error_trap = zeros(size(N_vals));

for i = 1:length(N_vals)
    N = N_vals(i);
    h = -T/N;
    t = linspace(T,0,N+1);

    % Initialize the reserves
    V_euler = zeros(1,N+1);
    V_RK = zeros(1,N+1);
    V_trap = zeros(1,N+1);

    % creating first entry of array as terminal condition
    V_euler(1) = S;
    V_RK(1) = S;
    V_trap(1) = S;

    % Solve using numerical methods backwards
    for n = 1:N
        V_euler(n+1) = my_Euler_thiele(t(n),V_euler(n),h,delta,P,S,increased_mu);
        V_RK(n+1) = my_RK_thiele(t(n),V_RK(n),h,delta,P,S,increased_mu);
        V_trap(n+1) = my_trapezoidal_thiele(t(n),V_trap(n),h,delta,P,S,increased_mu);
    end
    
    %calculate and record exact reserve at time t
    V_exact = V_exact_constant(t);

    %Then find max error for each method across the policy term length
    error_euler(i) = max(abs(V_euler- V_exact));
    error_RK(i) = max(abs(V_RK- V_exact));
    error_trap(i) = max(abs(V_trap- V_exact));
end


%impose tolerance for 'reasonable' reserves
tol = 0.01*S; %we'll say 1% of death benefit

best_h_euler = NaN;
best_h_RK = NaN;
best_h_trap = NaN;

% Find last spot (index) where error is small lower then the tolerance
idx_euler = find(error_euler <= tol,1,'last');
idx_RK = find(error_RK <= tol,1,'last');
idx_trap = find(error_trap <= tol,1,'last');

if isempty(idx_euler) == false
    best_h_euler = max(h_vals(idx_euler));
end

if isempty(idx_RK) == false
    best_h_RK = max(h_vals(idx_RK));
end

if isempty(idx_trap) == false
    best_h_trap = max(h_vals(idx_trap));
end

%Create chart with maximum h, and the intended h bound for each method
%set methods as rows and values as columns
methods = {'Euler'; 'RK4'; 'Trapezoidal'};
LowerBounded_stability_results = table(methods, ...
    [best_h_euler; best_h_RK; best_h_trap], [hmax_euler; hmax_RK; hmax_trap], 'VariableNames', {'Method', 'Largest h before unreasonable reserves', 'Stability bound'});
disp(LowerBounded_stability_results);
