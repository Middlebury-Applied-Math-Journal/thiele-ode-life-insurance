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

%Gompertz mortality standard values
B = 2.7e-6;
c = 1.124;


% Mortality parameters
mu_const = 0.01;
mu = @(t) mu_const;
%%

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
    error_euler(i) = max(abs(V_euler- V_exact)./abs(V_exact));
    error_RK(i) = max(abs(V_RK- V_exact)./abs(V_exact));
    error_trap(i) = max(abs(V_trap- V_exact)./abs(V_exact));
end


%impose tolerance for 'reasonable' reserves
tol = 0.05; %we'll say 1% of death benefit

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
mu_inc = 0.6;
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
N_vals = 400:-1:1; 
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
    error_euler(i) = max(abs(V_euler- V_exact)./abs(V_exact));
    error_RK(i) = max(abs(V_RK- V_exact)./abs(V_exact));
    error_trap(i) = max(abs(V_trap- V_exact)./abs(V_exact));
end


%impose tolerance for 'reasonable' reserves
tol = 0.05; %we'll say 1% of death benefit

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

%%
%Now we can plot the reserves under this increased mortality model to
%understadn what happens when the stability bounds are exceeded

%we will start with a h value under the stability bounds and increase it
inc_mu= 0.6;
test_mu = @(t) inc_mu;

%N_plotVals = [40, 20, 10, 5, 4, 3];
N_plotVals= [40, 5, 4];
h_plotVals = T./N_plotVals;
% create time array
time = linspace(T,0,1000);

figure;

for i = 1:length(N_plotVals)
    %find N value index in order to calculate corresponding h value 
    N = N_plotVals(i);
    h = -T/N;
    t = linspace(T,0,N+1);

    % prealocate reserve arrays
    V_euler = zeros(1,N+1);
    V_RK = zeros(1,N+1);
    V_trap = zeros(1,N+1);

    % Set up the first term as the terminal condition
    V_euler(1) = S;
    V_RK(1) = S;
    V_trap(1) = S;

    % Solve for all numerical methods
    for n = 1:N
        V_euler(n+1) = my_Euler_thiele(t(n),V_euler(n),h,delta,P,S,test_mu);
        V_RK(n+1) = my_RK_thiele(t(n),V_RK(n),h,delta,P,S,test_mu);
        V_trap(n+1) = my_trapezoidal_thiele(t(n),V_trap(n),h,delta,P,S,test_mu);
    end

    % Plot reserves in subplot 
    subplot(3,1,i);
    hold on;

    %first plot exact solution at corresponding times
    plot(time,V_exact_constant(time),'k--','LineWidth',2);

    plot(t,V_euler,'b-o','LineWidth',1.5);
    plot(t,V_RK,'r-o','LineWidth',1.5);
    plot(t,V_trap,'-o','LineWidth',1.5);

    xlabel('Time since Policy has Started (years)');
    ylabel('Reserve Value ($)');
    title(sprintf('Step Size h = %.3f',abs(h)));

    legend('Exact','Euler','RK4','Trapezoidal', ...
        'Location','best');

    %set(gca,'XDir','reverse');
    grid on;
    hold off;

end

sgtitle('Reserve Values under Constant Mortality as Step Size is Increased');
%%
%Creating initial estimated reserves error chart
%
% Now we will increase mortality behavior so stability bounds are lower
% (aka so we can exceed the bounds later)
mu_inc = 0.6;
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


%rerun same exp w new mortality defined 
N_vals = 400:-1:1; 
h_vals = T./N_vals; 
% ^ moving backwards, gradually increasing stepsizes as N decreases

%preallocating error arrays
T0error_euler = zeros(size(N_vals));
T0error_RK = zeros(size(N_vals));
T0error_trap = zeros(size(N_vals));

%preallocating reserve estimates
V0_euler = zeros(size(N_vals));
V0_RK = zeros(size(N_vals));
V0_trap = zeros(size(N_vals));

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
    T0error_euler(i) = abs(V_euler(end)- V_exact(end));
    T0error_RK(i) = abs(V_RK(end)- V_exact(end));
    T0error_trap(i) = abs(V_trap(end)- V_exact(end));

    %
    V0_euler(i) = V_euler(end);
    V0_RK(i) = V_RK(end);
    V0_trap(i) = V_trap(end);
end


%impose tolerance for 'reasonable' reserves
tol = 0.05; %we'll say 1% of death benefit

best_h_euler = NaN;
best_h_RK = NaN;
best_h_trap = NaN;

% Find last spot (index) where error is small lower then the tolerance
idx_euler = find(T0error_euler <= tol,1,'last');
idx_RK = find(T0error_RK <= tol,1,'last');
idx_trap = find(T0error_trap <= tol,1,'last');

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
stable_euler = h_vals <= hmax_euler;
stable_RK = h_vals <= hmax_RK;
T0_stability_results = table(h_vals', ...
    T0error_euler', ...
    T0error_RK', ...
    T0error_trap', ...
    stable_euler', stable_RK', ...
    'VariableNames', {'Step Size', ...
    'Euler Error', 'RK4 Error', 'Trapezoidal Error', ...
    'Euler Stable', 'RK4 Stable'});
disp(T0_stability_results);

%%
%Add other mortality models for quick discussion
ages = [30 50 70 90];

t=linspace(0, T,1000);
coloredLines = lines(length(ages));
%plottting
figure;

subplot(1,2,1);
hold on; 
% ^keeps previous age curve, stops MATLAB from replacing and only having last age

for i = 1:length(ages)
    x=ages(i);
    mu_t = B*c.^(x+t);
    hmax_euler = 2./(delta + mu_t);
    plot(t, hmax_euler, 'Color', ...
        coloredLines(i,:), 'LineWidth', 1.5, ...
        'DisplayName' , sprintf('Age %d', x));
end

xlabel('Time since policy was Issued (Years)')
ylabel('Step Size Bound (Years)')
ylim([0,75]);
title('Euler Method Stability Bounds')
legend('Location', 'best');
grid on;

subplot(1,2,2);
hold on; 
for i = 1:length(ages)
    x= ages(i);
    mu_t = B*c.^(x+t);
    hmax_RK = 2.7853./(delta + mu_t);
    plot(t, hmax_RK, 'Color', ...
        coloredLines(i,:), 'LineWidth', 1.5, ...
        'DisplayName' , sprintf('Age %d', x));
end

xlabel('Time since policy was Issued (Years)')
ylabel('Step Size Bound (Years)')
ylim([0,75]);
title('RK4 Method Stability Bounds')
legend('Location', 'best');
grid on;

sgtitle('Stability Bounds under Gompertz Age-dependent Mortality Model')
