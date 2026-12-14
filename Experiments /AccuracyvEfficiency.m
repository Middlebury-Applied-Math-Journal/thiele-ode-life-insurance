clear;
clc;
close all;
addpath('../SRC');
%%
%Gompertz Mortality

T=20; %old age so mortality behavior will increase rapidly  
delta = 0.04;
P = 2500; 
S= 100000; 

B = 2.7e-6;
c = 1.124;


%defining ages we will be looping through policy start date ages
ages = [30 50 70 90];
%as defiing N values to change step-sizes
N_vals = [10, 100,200,400,1000,2000,10000, 100000];
% 
%%
% 
% 
% %define matrix to save values 
% Gompertz_euler = zeros(length(ages),length(N_vals));
% Gompertz_RK = zeros(length(ages),length(N_vals));
% Gompertz_trap = zeros(length(ages),length(N_vals));
% Gompertz_exact = zeros(size(ages));
% 
% %creating time arrays to store CPU times 
% Gompertz_time_euler = zeros(length(ages),length(N_vals));
% Gompertz_time_RK = zeros(length(ages),length(N_vals));
% Gompertz_time_trap = zeros(length(ages),length(N_vals));
% 
% %loop through policy starting age
% colors = lines(length(ages));
% figure;
% hold on;
% for j = 1:length(ages)
%     x = ages(j);
%     %mortality must be in this loop because it changes with age
%     mu = @(t) B*c.^(x+t);
% 
%     V0_euler = zeros(size(N_vals));
%     V0_RK = zeros(size(N_vals));
%     V0_trap = zeros(size(N_vals));
% 
%     for i = 1:length(N_vals)
%         N = N_vals(i);
%         h = -T/N;
%         t = linspace(T,0,N+1);
% 
%         % Initialize the reserves
%         V_euler = zeros(1,N+1);
%         V_RK = zeros(1,N+1);
%         V_trap = zeros(1,N+1);
% 
% 
%         % Solve using numerical methods
%     repeats = 100;
%     tic;
%     for r=1:repeats
%         V_euler(1) = S;
%         for n = 1:N
%             V_euler(n+1) = my_Euler_thiele(t(n),V_euler(n),h,delta,P,S,mu);
%         end
%     end
%     Gompertz_time_euler(j,i) = toc/repeats;
% 
%     % RK4
%     tic;
%     for r=1:repeats
%         V_RK(1) = S;
%         for n = 1:N
%             V_RK(n+1) = my_RK_thiele(t(n),V_RK(n),h,delta,P,S,mu);
%         end
%     end
%     Gompertz_time_RK(j,i) = toc/repeats;
% 
%     % Trapezoidal
%     tic;
%     for r=1:repeats
%         V_trap(1) = S;
%         for n = 1:N
%             V_trap(n+1) = my_trapezoidal_thiele(t(n),V_trap(n),h,delta,P,S,mu);
%         end
%     end
%     Gompertz_time_trap(j,i) = toc/repeats;
% 
%         % Store reserve at t = 0 for each step size
%         V0_euler(i) = V_euler(end);
%         V0_RK(i) = V_RK(end);
%         V0_trap(i) = V_trap(end);
% 
% 
%     end
%     Gompertz_euler(j,:) = V0_euler;
%     Gompertz_RK(j,:) = V0_RK;
%     Gompertz_trap(j,:) = V0_trap;
% 
%     %calculate refrence solution for Gompertz
%     I = @(t) exp(-delta*t - (B*c.^(x+t))/log(c));
%     full_int_gomp = @(s) I(s).*(P-S*mu(s));
%     integral_sol_gomp = integral(full_int_gomp,0,T);
%     Gompertz_exact(j) = (I(T)*S - integral_sol_gomp)/I(0);
% 
%     % Plot numerical reserves for this age
%     plot(T./N_vals,V0_euler,'o-', ...
%         'Color',colors(j,:),'LineWidth',1.5, ...
%         'DisplayName',sprintf('Euler at Age %d',x));
% 
%     plot(T./N_vals,V0_RK,'s-', ...
%         'Color',colors(j,:),'LineWidth',1.5, ...
%         'DisplayName',sprintf('RK4 at Age %d',x));
% 
%     plot(T./N_vals,V0_trap,'^-', ...
%         'Color',colors(j,:),'LineWidth',1.5, ...
%         'DisplayName',sprintf('Trapezoidal at Age %d',x));
% 
%     yline(Gompertz_exact(j), '--', ...
%     'Color',colors(j,:), ...
%     'LineWidth',2, ...
%     'DisplayName',sprintf('Exact Solution Expected at age %d',ages(j)));
% end
% 
% xlabel('Absolute Step Size |h|');
% ylabel('Reserve at t = 0 ($)');
% ylim([0 100000])
% title('Numerical Reserves by Age under Gompertz Mortality');
% legend('Location','eastoutside');
% grid on;


%%

% %%
% Makeham 
% T = 20;
% S = 100000;
% P = 2500;
% delta = 0.04;
% x = 70;
% 
% % Seting up Makeham mortality parameters
% A = 0.00022;
% B = 2.7e-6;
% c = 1.124;
% 
% %defining ages we will be looping through policy start date ages
% ages = [30 50 70 90];
% %as defiing N values to change step-sizes
% N_vals = [10, 100,200,400,1000,2000,10000, 100000];
% %initiatling 
% Makeham_euler = zeros(length(ages),length(N_vals));
% Makeham_RK = zeros(length(ages),length(N_vals));
% Makeham_trap = zeros(length(ages),length(N_vals));
% Makeham_exact = zeros(size(ages));
% 
% %creating time arrays to store CPU times 
% Makeham_time_euler = zeros(length(ages),length(N_vals));
% Makeham_time_RK = zeros(length(ages),length(N_vals));
% Makeham_time_trap = zeros(length(ages),length(N_vals));
% 
% colors = lines(length(ages));
% figure;
% hold on;
% %loop through policy starting age
% for j = 1:length(ages)
%     x = ages(j);
%     %mortality must be in this loop because it changes with age
%     mu = @(t) A + B*c.^(x+t);
% 
%     V0_euler = zeros(size(N_vals));
%     V0_RK = zeros(size(N_vals));
%     V0_trap = zeros(size(N_vals));
% 
%     for i = 1:length(N_vals)
%         N = N_vals(i);
%         h = -T/N;
%         t = linspace(T,0,N+1);
% 
%         % Initialize the reserves
%         V_euler = zeros(1,N+1);
%         V_RK = zeros(1,N+1);
%         V_trap = zeros(1,N+1);
% 
%         %creating first entry of array as terminal condition
%         V_euler(1) = S;
%         V_RK(1) = S;
%         V_trap(1) = S;
% 
%         % Solve using numerical methods
%         repeats = 100;
%         tic;
%         for r=1:repeats
%             V_euler(1) = S;
%             for n = 1:N
%                 V_euler(n+1) = my_Euler_thiele(t(n),V_euler(n),h,delta,P,S,mu);
%             end
%         end
%         Makeham_time_euler(j,i) = toc/repeats;
% 
%         % RK4
%         tic;
%         for r=1:repeats
%             V_RK(1) = S;
%             for n = 1:N
%                 V_RK(n+1) = my_RK_thiele(t(n),V_RK(n),h,delta,P,S,mu);
%             end
%         end
%         Makeham_time_RK(j,i) = toc/repeats;
% 
%         % Trapezoidal
%         tic;
%         for r=1:repeats
%             V_trap(1) = S;
%             for n = 1:N
%                 V_trap(n+1) = my_trapezoidal_thiele(t(n),V_trap(n),h,delta,P,S,mu);
%             end
%         end
%         Makeham_time_trap(j,i) = toc/repeats;
% 
%         % Store reserve at t = 0 for each step size
%         V0_euler(i) = V_euler(end);
%         V0_RK(i) = V_RK(end);
%         V0_trap(i) = V_trap(end);
% 
%     end
%     %updates the initiated arrays
%     Makeham_euler(j,:) = V0_euler;
%     Makeham_RK(j,:) = V0_RK;
%     Makeham_trap(j,:) = V0_trap;
% 
%     % Calculating the refrence solution for Makeham mortality
%     I = @(t) exp(-delta*t -A*t - (B*c.^(x+t))/log(c));
%     full_int_mak = @(s) I(s).*(P-S*mu(s));
%     integral_sol_mak = integral(full_int_mak,0,T);
%     Makeham_exact(j) = (I(T)*S - integral_sol_mak)/I(0);
% 
%     plot(T./N_vals,V0_euler,'o-', ...
%         'Color',colors(j,:),'LineWidth',1.5, ...
%         'DisplayName',sprintf('Euler at Age %d',x));
% 
%     plot(T./N_vals,V0_RK,'s-', ...
%         'Color',colors(j,:),'LineWidth',1.5, ...
%         'DisplayName',sprintf('RK4 at Age %d',x));
% 
%     plot(T./N_vals,V0_trap,'^-', ...
%         'Color',colors(j,:),'LineWidth',1.5, ...
%         'DisplayName',sprintf('Trapezoidal at Age %d',x));
%     yline(Makeham_exact(j), '--', ...
%     'Color',colors(j,:), ...
%     'LineWidth',2, ...
%     'DisplayName',sprintf('Exact Solution Expected at age %d',ages(j)));
% end
% 
% xlabel('Absolute Step Size |h|');
% ylabel('Reserve at t = 0 ($)');
% ylim([0 100000])
% title('Numerical Reserves by Age under Makeham Mortality');
% legend('Location','eastoutside');
% grid on;
% 
% 
% 

%%
% CPU experiments

%%
% Constant Mortality 
T = 20;
S = 100000;
P = 2500;
delta = 0.04;
x = 70; %age

% mortality
mu_const = 0.01;
mu = @(t) mu_const;


%creating timegrid
N_vals = [1:20, 25, 30,40, 50, 75, 100,150, 200, 300, 400, 500, 600, 700, 1000, 2000, 10000, 100000];

%preallocte reserve arrays
V0_euler = zeros(size(N_vals));
V0_RK = zeros(size(N_vals));
V0_trap = zeros(size(N_vals));

%preallocate CPU arrays
ConstantCPU_euler = zeros(size(N_vals));
ConstantCPU_RK = zeros(size(N_vals));
ConstantCPU_trap = zeros(size(N_vals));

for i = 1:length(N_vals)
    N = N_vals(i);
    h = -T/N;
    t = linspace(T,0,N+1);
    % Initialize the reserves
    V_euler = zeros(1,N+1);
    V_RK = zeros(1,N+1);
    V_trap = zeros(1,N+1);

    %creating first entry of array as terminal condition
    V_euler(1) = S;
    V_RK(1) = S;
    V_trap(1) = S;
    
    % Solve using numerical methods averaging over 100 repeated simulations
    repeats = 1000;
    tic;
    for r=1:repeats
        V_euler(1) = S;
        for n = 1:N
            V_euler(n+1) = my_Euler_thiele(t(n),V_euler(n),h,delta,P,S,mu);
        end
    end
    ConstantCPU_euler(i) = toc/repeats;

    % RK4
    tic;
    for r=1:repeats
        V_RK(1) = S;
        for n = 1:N
            V_RK(n+1) = my_RK_thiele(t(n),V_RK(n),h,delta,P,S,mu);
        end
    end
    ConstantCPU_RK(i) = toc/repeats;

    % Trapezoidal
    tic;
    for r=1:repeats
        V_trap(1) = S;
        for n = 1:N
            V_trap(n+1) = my_trapezoidal_thiele(t(n),V_trap(n),h,delta,P,S,mu);
        end
    end
    ConstantCPU_trap(i) = toc/repeats;


    % Store reserve at t = 0 for each step size
    V0_euler(i) = V_euler(end);
    V0_RK(i) = V_RK(end);
    V0_trap(i) = V_trap(end);

end


%Setting up components
A= delta +mu_const;
B= P-mu_const*S;

% Creating exact reserve
V_exact_constant = @(t) -B/A + (S + B/A)*exp(A*(t-T));
V_constant = V_exact_constant(0);


 
% Save results to later plot together
Constant_euler = V0_euler;
Constant_RK = V0_RK;
Constant_trap = V0_trap;
Constant_exact = V_constant;

%error
constanterror_euler = abs(Constant_euler - Constant_exact);
constanterror_RK = abs(Constant_RK - Constant_exact);
constanterror_trap = abs(Constant_trap - Constant_exact);

results = table(N_vals', (T./N_vals)',V0_euler', V0_RK', V0_trap', ...
    V_constant*ones(size(N_vals')), ...
    constanterror_euler', constanterror_RK', constanterror_trap', ...
    ConstantCPU_euler',ConstantCPU_RK', ConstantCPU_trap', ...
    'VariableNames', {'N','StepSize', ...
    'EulerReserve','RK4Reserve','TrapezoidalReserve', ...
    'Exact Reserve', 'Euler Error', 'RK4 Error', 'Trapezoidal Error', ...
    'Euler CPU', 'RK4 CPU', 'Trapezoidal CPU'});
disp(results);

condensed_results = table( (T./N_vals)', ...
    constanterror_euler', constanterror_RK', constanterror_trap', ...
    ConstantCPU_euler',ConstantCPU_RK', ConstantCPU_trap', ...
    'VariableNames', {'StepSize', ...
    'Euler Error', 'RK4 Error', 'Trapezoidal Error', ...
    'Euler CPU', 'RK4 CPU', 'Trapezoidal CPU'});
disp(condensed_results);

% % Now we are creating a tolerance bound 
% 
% tolerances = [1000 100, 1, 0.01, 0.001];
% 
% comp_times = NaN(length(tolerances),3);
% 
% for k = 1:length(tolerances)
%     tol = tolerances(k);
% 
%     % Finding minimum time meeting the tolerance out of all the steo sizes
%     % tested
%     time_euler = min(ConstantCPU_euler(constanterror_euler <= tol));
%     time_RK = min(ConstantCPU_RK(constanterror_RK <= tol));
%     time_trap = min(ConstantCPU_trap(constanterror_trap <= tol));
%     if isempty(time_euler)
%         comp_times(k,1) = NaN;
%     else
%         comp_times(k,1) = time_euler;
%     end
% 
%     if isempty(time_RK)
%         comp_times(k,2) = NaN;
%     else
%         comp_times(k,2) = time_RK;
%     end
% 
%     if isempty(time_trap)
%         comp_times(k,3) = NaN;
%     else
%         comp_times(k,3) = time_trap;
%     end
% 
%     fprintf('Tolerance: $%.2f\n',tol);
%     fprintf('CPU Euler: %.6f seconds\n',time_euler);
%     fprintf('CPU RK4: %.6f seconds\n',time_RK);
%     fprintf('CPU Trapezoidal: %.6f seconds\n\n',time_trap);
% 
% end
% ConstantCPU = comp_times;

% time increases between methods
tolerances = [1000 100, 1, 0.01, 0.001];

%set up set sizes (h values)
h_val = T./N_vals;

%creating a matrix with rows of tolerances and columns three methods
stepsizes = NaN(length(tolerances),3); 
comp_times = NaN(length(tolerances),3);
exact_error =NaN(length(tolerances),3);
%tol is rows, columns, 3 methods

for k = 1:length(tolerances)
    tol = tolerances(k);

    % Find first N where error is small enough
    Step_idx_euler = find(constanterror_euler <= tol,1,'first');
    Step_idx_RK = find(constanterror_RK <= tol,1,'first');
    Step_idx_trap = find(constanterror_trap <= tol,1,'first');

    if isempty(Step_idx_euler) == false
        stepsizes(k,1) = max(h_val(Step_idx_euler));
        comp_times(k,1) = ConstantCPU_euler(Step_idx_euler);
        exact_error(k,1)=constanterror_euler(Step_idx_euler);
    end

    if isempty(Step_idx_RK) == false
        stepsizes(k,2) = max(h_val(Step_idx_RK));
        comp_times(k,2) = ConstantCPU_RK(Step_idx_RK);
        exact_error(k,2)=constanterror_RK(Step_idx_RK);
    end

    if isempty(Step_idx_trap) == false
        stepsizes(k,3) = max(h_val(Step_idx_trap));
        comp_times(k,3) = ConstantCPU_trap(Step_idx_trap);
        exact_error(k,3)=constanterror_trap(Step_idx_trap);
    end
end

% Display results
hollistic_results = table(tolerances', ...
    stepsizes(:,1),stepsizes(:,2), stepsizes(:,3), ...
    exact_error(:,1),exact_error(:,2), exact_error(:,3), ...
    comp_times(:,1), comp_times(:,2), comp_times(:,3), ...
    'VariableNames', {'Tolerance', ...
    'Euler h','RK4 h','Trapezoidal h', ...
    'Euler Error','RK4 Error','Trapezoidal Error', ...
    'Euler CPU','RK4 CPU','Trapezoidal CPU'});

disp(hollistic_results);
%%
%%Confusing plot - (leave as comment rigth now)

% %Plotting CPU times vs Step-size
% 
% figure;
% 
% % Gompertz Mortality
% subplot(1,2,1);
% hold on;
% % Plot age 70 (third row of N_vals = [1,2,4,10,20])
% j = 3;
% 
% %plotting age 70 thorugh all h values
% plot(T./N_vals,Gompertz_time_euler(j,:),'LineWidth',1.5, 'Color', 'b');
% plot(T./N_vals,Gompertz_time_RK(j,:),'LineWidth',1.5,'Color', 'r');
% plot(T./N_vals,Gompertz_time_trap(j,:),'LineWidth',1.5);
% 
% xlabel('Absolute Step Size |h|');
% ylabel('CPU Time in seconds');
% ylim([0 0.0005])
% title('Gompertz Mortality at Age 70');
% legend('Euler','RK4','Trapezoidal');
% grid on;
% 
% 
% % Makeham Mortality
% subplot(1,2,2);
% hold on;
% 
% plot(T./N_vals,Makeham_time_euler(j,:),'LineWidth',1.5, 'Color', 'b');
% plot(T./N_vals,Makeham_time_RK(j,:),'LineWidth',1.5, 'Color', 'r');
% plot(T./N_vals,Makeham_time_trap(j,:),'LineWidth',1.5);
% 
% xlabel('Absolute Step Size |h|');
% ylabel('CPU Time in seconds)');
% ylim([0 0.0005])
% title('Makeham Mortality at Age 70');
% legend('Euler','RK4','Trapezoidal');
% grid on;
% 
% sgtitle('Step-Size vs. CPU Time');

%%
% Errors vs CPU time
% 
% %Gompertz Mortality
% error_euler = abs(Gompertz_euler(j,:) - Gompertz_exact(j));
% error_RK = abs(Gompertz_RK(j,:) - Gompertz_exact(j));
% error_trap = abs(Gompertz_trap(j,:) - Gompertz_exact(j));
% 
% %plotting
% figure;
% j = 3;
% subplot(1,2,1);
% hold on;
% 
% plot(Gompertz_time_euler(j,:),error_euler,'LineWidth',1.5, 'Color', 'b');
% plot(Gompertz_time_RK(j,:),error_RK,'LineWidth',1.5, 'Color', 'r');
% plot(Gompertz_time_trap(j,:),error_trap,'LineWidth',1.5);
% 
% xlabel('CPU Time (in seconds)');
% ylabel('Absolute Error (in dollars)');
% xlim([0 0.03]);
% ylim([0 0.0005]);
% title('Gompertz Mortality at Age 70');
% legend('Euler','RK4','Trapezoidal');
% grid on;
% 
% 
% %Makeham Mortality
% error_euler = abs(Makeham_euler(j,:) - Makeham_exact(j));
% error_RK = abs(Makeham_RK(j,:) - Makeham_exact(j));
% error_trap = abs(Makeham_trap(j,:) - Makeham_exact(j));
% 
% %plotting
% subplot(1,2,2);
% hold on;
% 
% plot(Makeham_time_euler(j,:),error_euler,'LineWidth',1.5, 'Color', 'b');
% plot(Makeham_time_RK(j,:),error_RK,'LineWidth',1.5, 'Color', 'r');
% plot(Makeham_time_trap(j,:),error_trap,'LineWidth',1.5);
% 
% xlabel('CPU Time (in seconds)');
% ylabel('Absolute Error (in dollars)');
% xlim([0 0.03]);
% ylim([0 0.0005]);
% title('Makeham Mortality at Age 70');
% legend('Euler','RK4','Trapezoidal');
% grid on;
% 
% sgtitle('CPU Time vs. Absolute Error');

%%
% Error v Step-size
% 
% error_euler = abs(Gompertz_euler(j,:) - Gompertz_exact(j));
% error_RK = abs(Gompertz_RK(j,:) - Gompertz_exact(j));
% error_trap = abs(Gompertz_trap(j,:) - Gompertz_exact(j));
% 
% figure;
% j = 3;
% subplot(1,2,1);
% hold on;
% 
% plot(T./N_vals,error_euler,'LineWidth',1.5, 'Color', 'b');
% plot(T./N_vals,error_RK,'LineWidth',1.5, 'Color', 'r');
% plot(T./N_vals,error_trap,'LineWidth',1.5);
% 
% xlabel('Absolute Step Size |h|');
% ylabel('Absolute Error (in dollars)');
% xlim([0 2]);
% ylim([0 1]);
% title('Gompertz Mortality at Age 70');
% legend('Euler','RK4','Trapezoidal');
% grid on;
% 
% 
% %Makeham Mortality
% %plotting
% % Makeham errors
% error_euler = abs(Makeham_euler(j,:) - Makeham_exact(j));
% error_RK = abs(Makeham_RK(j,:) - Makeham_exact(j));
% error_trap = abs(Makeham_trap(j,:) - Makeham_exact(j));
% 
% subplot(1,2,2);
% hold on;
% 
% plot(T./N_vals,error_euler,'LineWidth',1.5, 'Color', 'b');
% plot(T./N_vals,error_RK,'LineWidth',1.5, 'Color', 'r');
% plot(T./N_vals,error_trap,'LineWidth',1.5);
% 
% xlabel('Absolute Step Size |h|');
% ylabel('Absolute Error (in dollars)');
% xlim([0 10]);
% ylim([0 1]);
% title('Makeham Mortality at Age 70');
% legend('Euler','RK4','Trapezoidal');
% grid on;
% 
% sgtitle('Step- Size vs. Absolute Error');

%% 
% Accuracy vs Computational Efficiency
% 
% j = 3; % Age 70
% 
% tolerances = [1000 100, 1, 0.01, 0.001];
% 
% % Gompertz errors
% error_euler = abs(Gompertz_euler(j,:) - Gompertz_exact(j));
% error_RK = abs(Gompertz_RK(j,:) - Gompertz_exact(j));
% error_trap = abs(Gompertz_trap(j,:) - Gompertz_exact(j));
% 
% comp_times = NaN(length(tolerances),3);
% 
% for k = 1:length(tolerances)
%     tol = tolerances(k);
% 
%     % Minimum measured time meeting the tolerance
%     time_euler = min(Gompertz_time_euler(j,error_euler <= tol));
%     time_RK = min(Gompertz_time_RK(j,error_RK <= tol));
%     time_trap = min(Gompertz_time_trap(j,error_trap <= tol));
%     if isempty(time_euler)
%         comp_times(k,1) = NaN;
%     else
%         comp_times(k,1) = time_euler;
%     end
% 
%     if isempty(time_RK)
%         comp_times(k,2) = NaN;
%     else
%         comp_times(k,2) = time_RK;
%     end
% 
%     if isempty(time_trap)
%         comp_times(k,3) = NaN;
%     else
%         comp_times(k,3) = time_trap;
%     end
% 
%     fprintf('Tolerance: $%.2f\n',tol);
%     fprintf('CPU Euler: %.6f seconds\n',time_euler);
%     fprintf('CPU RK4: %.6f seconds\n',time_RK);
%     fprintf('CPU Trapezoidal: %.6f seconds\n\n',time_trap);
% 
% end
% Gompertz_comp_times = comp_times;
% 
% %plot
% figure;
% hold on;
% 
% plot(1:length(tolerances),comp_times(:,1),'LineWidth',1.5, 'Color', 'b');
% plot(1:length(tolerances),comp_times(:,2),'LineWidth',1.5, 'Color', 'r');
% plot(1:length(tolerances),comp_times(:,3),'LineWidth',1.5);
% 
% 
% xticks(1:length(tolerances));
% xticklabels(string(tolerances));
% xlabel('Maximum Acceptable Error (Tolerance in $)');
% ylabel('CPU time (seconds)');
% ylim([0 0.0005]);
% title('Tradeoff of Accuracy vs Computational Time under Gompertz Mortality');
% legend('Euler','RK4','Trapezoidal');
% grid on;

%%
%
% j = 3; % Age 70
% 
% tolerances = [1000 100, 1, 0.01, 0.001];
% 
% % Makeham errors
% error_euler = abs(Makeham_euler(j,:) - Makeham_exact(j));
% error_RK = abs(Makeham_RK(j,:) - Makeham_exact(j));
% error_trap = abs(Makeham_trap(j,:) - Makeham_exact(j));
% 
% comp_times = NaN(length(tolerances),3);
% 
% for k = 1:length(tolerances)
%     tol = tolerances(k);
% 
%     % Minimum measured time meeting the tolerance
%     time_euler = min(Makeham_time_euler(j,error_euler <= tol));
%     time_RK = min(Makeham_time_RK(j,error_RK <= tol));
%     time_trap = min(Makeham_time_trap(j,error_trap <= tol));
%     if isempty(time_euler)
%         comp_times(k,1) = NaN;
%     else
%         comp_times(k,1) = time_euler;
%     end
% 
%     if isempty(time_RK)
%         comp_times(k,2) = NaN;
%     else
%         comp_times(k,2) = time_RK;
%     end
% 
%     if isempty(time_trap)
%         comp_times(k,3) = NaN;
%     else
%         comp_times(k,3) = time_trap;
%     end
% 
%     fprintf('Tolerance: $%.2f\n',tol);
%     fprintf('CPU Euler: %.6f seconds\n',time_euler);
%     fprintf('CPU RK4: %.6f seconds\n',time_RK);
%     fprintf('CPU Trapezoidal: %.6f seconds\n\n',time_trap);
% 
% end
% Makeham_comp_times = comp_times;
% %plot
% figure;
% hold on;
% 
% plot(1:length(tolerances),comp_times(:,1),'LineWidth',1.5, 'Color', 'b');
% plot(1:length(tolerances),comp_times(:,2),'LineWidth',1.5, 'Color', 'r');
% plot(1:length(tolerances),comp_times(:,3),'LineWidth',1.5);
% 
% 
% xticks(1:length(tolerances));
% xticklabels(string(tolerances));
% xlabel('Maximum Acceptable Error (Tolerance in $)');
% ylabel('CPU time (seconds)');
% ylim([0 0.0005]);
% title('Tradeoff of Accuracy vs Computational Time under Makeham Mortality');
% legend('Euler','RK4','Trapezoidal');
% grid on;
% 
% results_efficiency_mak = table(tolerances', ...
%     Makeham_comp_times(:,1), Makeham_comp_times(:,2), Makeham_comp_times(:,3), ...
%     'VariableNames', {'Tolerance', 'Euler', 'RK4', 'Trapezoidal'});
% 
% disp(results_efficiency_mak);
% 
% results_efficiency_gomp = table(tolerances', ...
%     Gompertz_comp_times(:,1), Gompertz_comp_times(:,2), Gompertz_comp_times(:,3), ...
%     'VariableNames', {'Tolerance','Euler','RK4','Trapezoidal'});
% 
% disp(results_efficiency_gomp );

%% combined to above opne singular loop
% % Finding maximum h needed for each tolerance to investigate why CPU 
% % time increases between methods
% tolerances = [1000 100, 1, 0.01, 0.001];
% 
% %set up set sizes (h values)
% h_val = T./N_vals;
% 
% %creating a matrix with rows of tolerances and columns three methods
% stepsizes = NaN(length(tolerances),3); 
% %tol is rows, columns, 3 methods
% 
% for k = 1:length(tolerances)
%     tol = tolerances(k);
% 
%     % Find first N where error is small enough
%     Step_idx_euler = find(constanterror_euler <= tol,1,'first');
%     Step_idx_RK = find(constanterror_RK <= tol,1,'first');
%     Step_idx_trap = find(constanterror_trap <= tol,1,'first');
% 
%     if isempty(Step_idx_euler) == false
%         stepsizes(k,1) = max(h_val(Step_idx_euler));
%     end
% 
%     if isempty(Step_idx_RK) == false
%         stepsizes(k,1) = max(h_val(Step_idx_RK));
%     end
% 
%     if isempty(Step_idx_trap) == false
%         stepsizes(k,1) = max(h_val(Step_idx_trap));
%     end
% end
% 
% % Display results
% results_steps = table(tolerances', ...
%     stepsizes(:,1), stepsizes(:,2),stepsizes(:,3), ...
%     constantCPU...
%     'VariableNames', {'Tolerance','Euler h Value','RK4 h Value','Trapezoidal h Value'});
% 
% disp(results_steps);
