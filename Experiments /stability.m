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
% A = 0.00022;
% B = 2.7e-6;
% c = 1.124;

%%
% Constant mortality 

%stability conditions
hmax_euler = 2/abs(delta + mu_const);
hmax_RK = 2.7853/abs(delta + mu_const);

fprintf('Euler (Constant) at age 30: |h| < %.10f\n',hmax_euler);
fprintf('RK4 (Constant) at age 30: |h| < %.10f\n',hmax_RK);

%%
% Setting up constant mortality exact solution
a= delta + mu_const;
b= P- mu_const*S;

% Creating exact reserve
V_exact_constant = @(t) -b/a + (S + b/a)*exp(a*(t-T));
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


% %% 
% % Makeham Mortality model
% mu_T = A + B*c^(x+T);
% 
% %stability conditions
% hmax_euler = 2/abs(delta + mu_T);
% hmax_RK = 2.7853/abs(delta + mu_T);
% 
% fprintf('Euler (Makeham) at age 30: |h| < %.10f\n',hmax_euler);
% fprintf('RK4 (Makeham)at age 30: |h| < %.10f\n',hmax_RK);
% 
% %% 
% % Gompertz Mortality model
% mu_T = B*c^(x+T);
% 
% %stability conditions
% hmax_euler = 2/abs(delta + mu_T);
% hmax_RK = 2.7853/abs(delta + mu_T);
% 
% fprintf('Euler (Gompertz) at age 30: |h| < %.10f\n',hmax_euler);
% fprintf('RK4 (Gompertz) at age 30: |h| < %.10f\n',hmax_RK);
% 
% %% 
% % Stability for Different Ages of policy start date (x)
% % Gompertz Mortality
% 
% ages = [20 30 40 50 60 70 80 90];
% 
% for x = ages
%     mu_T = B*c^(x+T);
% 
%     Gomp_hmax_euler = 2/abs(delta + mu_T);
%     Gomp_hmax_RK = 2.7853/abs(delta + mu_T);
% 
%     fprintf('Age %d:\n',x);
%     fprintf('Euler |h| < %.4f\n',Gomp_hmax_euler);
%     fprintf('RK4   |h| < %.4f\n\n',Gomp_hmax_RK);
% 
% end

%% 
% Plotting Stability bounds under all mortality

t = linspace(0,T,200);

figure('Position',[100,100,1100,1000]);

% Euler for constant mortality 
subplot(2,2,1); %creates stacked subplots
mu_t = mu_const;
%calculating all stability bounds for all mortality vals
hmax_euler = 2./(delta + mu_t); 
yline(hmax_euler, 'LineWidth', 1.5)
    
xlabel('Time (years)');
ylabel('Maximum |h|');
ylim([0,75]);
title('Stability bound for Euler Method under Constant mortality');
legend('Location','best');
grid on;

% RK4 for constant mortality
subplot(3,2,2);
mu_t = mu_const;
hmax_RK = 2.7853./(delta + mu_t);
yline(hmax_RK, 'LineWidth', 1.5)

xlabel('Time (years)');
ylabel('Maximum |h|');
ylim([0,75]);
title('Stability Bound for RK4 Method under Constant Mortality');
legend('Location','best');
grid on;
%%
%other mortality models in comment now
%%%%
% %Euler for Gompertz Mortality
% subplot(3,2,3)
% hold on;
% for x = ages
%     %calculates mortality for age x for all time steps
%     mu_t = B*c.^(x+t);
%     %calculating all stability bounds for all mortality vals
%     hmax_euler = 2./(delta + mu_t); 
%     %num2str concerts numbers to a character array
%     plot(t,hmax_euler,'LineWidth',1.5,'DisplayName',['Age ',num2str(x)]);
% end
% 
% xlabel('Time (years)');
% ylabel('Maximum |h|');
% ylim([0,75]);
% title('Stability bound for Euler Method under Gompertz mortality');
% legend('Location','best');
% grid on;
% 
% % RK4 for Gompertz Mortality
% subplot(3,2,4);
% hold on;
% 
% for x = ages
%     mu_t = B*c.^(x+t);
%     hmax_RK = 2.7853./(delta + mu_t);
%     plot(t,hmax_RK,'LineWidth',1.5, 'DisplayName',['Age ',num2str(x)]);
% 
% end

% xlabel('Time (years)');
% ylabel('Maximum |h|');
% ylim([0,75]);
% title('Stability Bound for RK4 Method under Gompertz Mortality');
% legend('Location','best');
% grid on;

%%%%
% Euler for Makeham Mortality
% subplot(3,2,5); %creates stacked sub plots
% hold on;
% for x = ages
%     %calculates mortality for age x for all time steps
%     mu_t = A+ B*c.^(x+t);
%     %calculating all stability bounds for all mortality vals
%     hmax_euler = 2./(delta + mu_t); 
%     %num2str concerts numbers to a character array
%     plot(t,hmax_euler,'LineWidth',1.5,'DisplayName',['Age ',num2str(x)]);
% end
% 
% xlabel('Time (years)');
% ylabel('Maximum |h|');
% ylim([0,75]);
% title('Stability bound for Euler Method under Makeham Mortality');
% legend('Location','best');
% grid on;
% 
% 
% % RK4 for Makeham Mortality
% subplot(3,2,6);
% hold on;
% 
% for x = ages
%     mu_t = A+ B*c.^(x+t);
%     hmax_RK = 2.7853./(delta + mu_t);
%     plot(t,hmax_RK,'LineWidth',1.5, 'DisplayName',['Age ',num2str(x)]);
% 
% end
% 
% xlabel('Time (years)');
% ylabel('Maximum |h|');
% ylim([0,75]);
% title('Stability Bound for RK4 Method under Makeham Mortality');
% legend('Location','best');
% grid on;

% %%
% %Gompertz Mortality
% 
% T=20; %old age so mortality behavior will increase rapidly  
% delta = 0.04;
% P = 2500; 
% S= 100000; 
% 
% B = 2.7e-6;
% c = 1.124;
% 
% 
% %defining ages we will be looping through policy start date ages
% ages = [30 50 70 90];
% %as defiing N values to change step-sizes
% N_vals = [1,2,4,10,20];
% 
% %define matrix to save values 
% Gompertz_euler = zeros(length(ages),length(N_vals));
% Gompertz_RK = zeros(length(ages),length(N_vals));
% Gompertz_trap = zeros(length(ages),length(N_vals));
% Gompertz_exact = zeros(size(ages));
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
%         %creating first entry of array as terminal condition
%         V_euler(1) = S;
%         V_RK(1) = S;
%         V_trap(1) = S;
% 
%         % Solve using numerical methods
%         for n = 1:N
%             V_euler(n+1) = my_Euler_thiele(t(n),V_euler(n),h,delta,P,S,mu);
%             V_RK(n+1) = my_RK_thiele(t(n),V_RK(n),h,delta,P,S,mu);
%             V_trap(n+1) = my_trapezoidal_thiele(t(n),V_trap(n),h,delta,P,S,mu);
%         end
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
% end
% 
% xlabel('Absolute Step Size |h|');
% ylabel('Reserve at t = 0 ($)');
% title('Numerical Reserves by Age under Gompertz Mortality');
% legend('Location','eastoutside');
% grid on;
% 
%     %results = table(N_vals', (T./N_vals)',V0_euler', V0_RK', V0_trap', ...
%         %'VariableNames', {'N','StepSize', ...
%         %'EulerReserve','RK4Reserve','TrapezoidalReserve'});
% 
%     %disp(results);
% 
% 
% 
% 
% % Find reserve at year 10, indicated year of textbook. Same as 40 years old
% %YR0 = find(t == 0,1);
% %fprintf('Gompertz reserve at year 0: %.10f\n',Gompertz_exact(YR0));
% 
% error_gomp_euler = abs(Gompertz_euler - Gompertz_exact(:));
% error_gomp_RK = abs(Gompertz_RK - Gompertz_exact(:));
% error_gomp_trap = abs(Gompertz_trap - Gompertz_exact(:));

%figure;
%plot(T./N_vals,V0_euler,'o-','LineWidth',1.5);
%hold on;
%plot(T./N_vals,V0_RK,'s-','LineWidth',1.5);
%plot(T./N_vals,V0_trap,'^-','LineWidth',1.5);
%xlabel('Absolute Step Size |h|');
%ylabel('Reserve at t = 0 ($)');
%title('Numerical Reserves under Gompertz Mortality');
%legend('Euler','RK4','Trapezoidal','Location','best');
%grid on;
%% Makeham 
% T = 20;
% S = 100000;
% P = 2500;
% delta = 0.04;
% x = 70;
% 
% %defining ages we will be looping through policy start date ages
% ages = [30 50 70 90];
% %as defiing N values to change step-sizes
% N_vals = [1,2,4,10,20];
% %initiatling 
% Makeham_euler = zeros(length(ages),length(N_vals));
% Makeham_RK = zeros(length(ages),length(N_vals));
% Makeham_trap = zeros(length(ages),length(N_vals));
% Makeham_exact = zeros(size(ages));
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
%         for n = 1:N
%             V_euler(n+1) = my_Euler_thiele(t(n),V_euler(n),h,delta,P,S,mu);
%             V_RK(n+1) = my_RK_thiele(t(n),V_RK(n),h,delta,P,S,mu);
%             V_trap(n+1) = my_trapezoidal_thiele(t(n),V_trap(n),h,delta,P,S,mu);
%         end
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
% end
% 
% xlabel('Absolute Step Size |h|');
% ylabel('Reserve at t = 0 ($)');
% title('Numerical Reserves by Age under Gompertz Mortality');
% legend('Location','eastoutside');
% grid on;
% 
% 
% 
% 
% % Find reserve at year 10, indicated year of textbook. Same as 40 years old
% %YR0 = find(t == 0,1);
% %fprintf('Makeham reserve at year 0: %.10f\n',Makeham_exact(YR0));
% 
% error_mak_euler = abs(Makeham_euler - Makeham_exact(:));
% error_mak_RK = abs(Makeham_RK - Makeham_exact(:));
% error_mak_trap = abs(Makeham_trap - Makeham_exact(:));
% 
% %figure;
% 
% %plot(T./N_vals,V0_euler,'o-','LineWidth',1.5);
% %hold on;
% %plot(T./N_vals,V0_RK,'s-','LineWidth',1.5);
% %plot(T./N_vals,V0_trap,'^-','LineWidth',1.5);
% 
% %xlabel('Absolute Step Size |h|');
% %ylabel('Reserve at t = 0 ($)');
% %title('Numerical Reserves under Makeham Mortality');
% %legend('Euler','RK4','Trapezoidal','Location','best');
% %grid on;

%% Constant Mortality 

T = 20;
S = 100000;
P = 2500;
delta = 0.04;
x = 70; %age

% mortality
mu_const = 0.01;
mu = @(t) mu_const;


%creating timegrid
N_vals = [1,2,4,10,20];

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

    %creating first entry of array as terminal condition
    V_euler(1) = S;
    V_RK(1) = S;
    V_trap(1) = S;

    % Solve using numerical methods
    for n = 1:N
        V_euler(n+1) = my_Euler_thiele(t(n),V_euler(n),h,delta,P,S,mu);
        V_RK(n+1) = my_RK_thiele(t(n),V_RK(n),h,delta,P,S,mu);
        V_trap(n+1) = my_trapezoidal_thiele(t(n),V_trap(n),h,delta,P,S,mu);
    end

    % Store reserve at t = 0 for each step size
    V0_euler(i) = V_euler(end);
    V0_RK(i) = V_RK(end);
    V0_trap(i) = V_trap(end);

end


results = table(N_vals', (T./N_vals)',V0_euler', V0_RK', V0_trap', ...
    'VariableNames', {'N','StepSize', ...
    'EulerReserve','RK4Reserve','TrapezoidalReserve'});

disp(results);
%Setting up components
A= delta +mu_const;
B= P-mu_const*S;

% Creating exact reserve
V_exact_constant = @(t) -B/A + (S + B/A)*exp(A*(t-T));
V_constant = V_exact_constant(0);

% Find reserve at year 10, indicated year of textbook. Same as 40 years old
YR0 = find(t == 0,1);
fprintf('Constant reserve at year 0: %.10f\n',V_constant);

error_euler = abs(V0_euler - V_constant);
error_RK = abs(V0_RK - V_constant);
error_trap = abs(V0_trap - V_constant);

%figure;

%plot(T./N_vals,V0_euler,'o-','LineWidth',1.5);
%hold on;
%plot(T./N_vals,V0_RK,'s-','LineWidth',1.5);
%plot(T./N_vals,V0_trap,'^-','LineWidth',1.5);
%yline(V_constant, 'k--', 'LineWidth', 1.5);
%xlabel('Absolute Step Size |h|');
%ylabel('Reserve at t = 0 ($)');
%title('Numerical Reserves under Constant Mortality');
%legend('Euler','RK4','Trapezoidal','Location','best');

% Save results to plot together
Constant_euler = V0_euler;
Constant_RK = V0_RK;
Constant_trap = V0_trap;
Constant_exact = V_constant;

%%
%Plotting all three mortality models together

h_vals = T./N_vals;

figure('Position',[100,100,1500,450]);

% Constant Mortality
subplot(1,3,1);
plot(h_vals,Constant_euler,'o-','LineWidth',1.5);
hold on;
plot(h_vals,Constant_RK,'s-','LineWidth',1.5);
plot(h_vals,Constant_trap,'^-','LineWidth',1.5);
yline(Constant_exact,'k--','LineWidth',1.5);

xlabel('Absolute Step Size |h|');
ylabel('Reserve at t = 0 ($)');
title('Constant Mortality');
legend('Euler','RK4','Trapezoidal','Reference','Location','best');
grid on;

% Gompertz Mortality
subplot(1,3,2);
plot(h_vals,Gompertz_euler,'o-','LineWidth',1.5);
hold on;
plot(h_vals,Gompertz_RK,'s-','LineWidth',1.5);
plot(h_vals,Gompertz_trap,'^-','LineWidth',1.5);
yline(Gompertz_exact(j),'--', ...
    'Color',colors(j,:), 'LineWidth',2.5, ...
    'DisplayName',sprintf('Exact Solution at age %d',ages(j)));

xlabel('Absolute Step Size |h|');
ylabel('Reserve at t = 0 ($)');
title('Gompertz Mortality');
legend('Euler','RK4','Trapezoidal','Reference','Location','best');
grid on;

% Makeham Mortality
subplot(1,3,3);
plot(h_vals,Makeham_euler,'o-','LineWidth',1.5);
hold on;
plot(h_vals,Makeham_RK,'s-','LineWidth',1.5);
plot(h_vals,Makeham_trap,'^-','LineWidth',1.5);
yline(Makeham_exact(j),'--', ...
    'Color',colors(j,:), 'LineWidth',2.5, ...
    'DisplayName',sprintf('Exact Solution at age %d',ages(j)));

xlabel('Absolute Step Size |h|');
ylabel('Reserve at t = 0 ($)');
title('Makeham Mortality');
legend('Euler','RK4','Trapezoidal','Reference','Location','best');
grid on;
%%

%% 
% Reserves under different mortality models plotted side by side
figure;

colors = lines(length(ages));

% Constant Mortakity
subplot(1,3,1);
hold on;

plot(T./N_vals,Constant_euler,'o-','LineWidth',1.5);
plot(T./N_vals,Constant_RK,'s-','LineWidth',1.5);
plot(T./N_vals,Constant_trap,'^-','LineWidth',1.5);

yline(Constant_exact,'k--','Exact','LineWidth',2.5);

xlabel('Absolute Step Size |h|');
ylabel('Reserve at t = 0 (Reserve needed at start of Policy)');
title('Constant Mortality');
legend('Euler','RK4','Trapezoidal','Exact','Location','best');
grid on;


% Gompertz
subplot(1,3,2);
hold on;

for j = 1:length(ages)
    plot(T./N_vals,Gompertz_euler(j,:),'o-', ...
        'Color',colors(j,:),'LineWidth',1.5, 'DisplayName',sprintf('Euler at age %d', ages(j)));
    plot(T./N_vals,Gompertz_RK(j,:),'s-', ...
        'Color',colors(j,:),'LineWidth',1.5, 'DisplayName',sprintf('RK4 at age %d', ages(j)));
    plot(T./N_vals,Gompertz_trap(j,:),'^-', ...
        'Color',colors(j,:),'LineWidth',1.5,'DisplayName',sprintf('Trapezoidal at age %d', ages(j)));
    
    yline(Gompertz_exact(j), 'k--', 'Exact', 'LineWidth', 2.5, ...
    sprintf('Exact Solution at age %d', ages(j)));
end


xlabel('Absolute Step Size |h|');
ylabel('Reserve at t = 0 (Reserve needed at start of Policy)');
title('Gompertz Mortality');
legend('Euler','RK4','Trapezoidal','Color',colors(j,:),'Location','best');
grid on;


% Makeham
subplot(1,3,3);
hold on;

for j = 1:length(ages)

    plot(T./N_vals,Makeham_euler(j,:),'o-', ...
        'Color',colors(j,:),'LineWidth',1.5, 'DisplayName',sprintf('Euler at age %d', ages(j)));

    plot(T./N_vals,Makeham_RK(j,:),'s--', ...
        'Color',colors(j,:),'LineWidth',1.5, ...
        'DisplayName',sprintf('RK4 at age %d', ages(j)));

    plot(T./N_vals,Makeham_trap(j,:),'^:', ...
        'Color',colors(j,:),'LineWidth',1.5, ...
        'DisplayName',sprintf('Trapezoidal at age %d', ages(j)));
    
    yline(Makeham_exact(j), 'k--', 'Color',colors(j,:), 'LineWidth', 2.5, ...
    sprintf('Exact Solution at age %d', ages(j)));

end

xlabel('Absolute Step Size |h|');
ylabel('Reserve at t = 0 ($)');
title('Makeham Mortality');
grid on;

sgtitle('Comparison of Numerical Reserves Across Mortality Models');



%% Comparison of Accuracy and Stability Restrictions

% Parameters
T = 20;
x = 90;
delta = 0.04;
P = 2500;
S = 100000;

% Gompertz mortality
B = 2.7e-6;
c = 1.124;
mu = @(t) B*c.^(x+t);

% Error tolerances
tolerances = [1000, 100, 1, 0.01, 0.001];

% Step counts for accuracy experiment
N_accuracy = [1, 2, 4, 10, 20, 40, 80, 100, ...
              200, 400, 1000, 2000, 10000, 100000];

h_accuracy = T./N_accuracy;

% Calculate reference reserve at t = 0
I = @(t) exp(-delta*t - (B*c.^(x+t))/log(c));
full_int_gomp = @(s) I(s).*(P-S*mu(s));

V_exact = (I(T)*S - integral(full_int_gomp,0,T))/I(0);

% Initialize error arrays
error_euler = zeros(size(N_accuracy));
error_RK = zeros(size(N_accuracy));
error_trap = zeros(size(N_accuracy));

% Calculate reserves for each step size
for i = 1:length(N_accuracy)
    N = N_accuracy(i);
    h = -T/N;
    t = linspace(T,0,N+1);

    V_euler = zeros(1,N+1);
    V_RK = zeros(1,N+1);
    V_trap = zeros(1,N+1);

    % Terminal conditions
    V_euler(1) = S;
    V_RK(1) = S;
    V_trap(1) = S;

    % Solve using numerical methods
    for n = 1:N
        V_euler(n+1) = my_Euler_thiele(t(n),V_euler(n),h,delta,P,S,mu);

        V_RK(n+1) = my_RK_thiele(t(n),V_RK(n),h,delta,P,S,mu);

        V_trap(n+1) = my_trapezoidal_thiele(t(n),V_trap(n),h,delta,P,S,mu);

    end

    % Calculate errors
    error_euler(i) = abs(V_euler(end)-V_exact);
    error_RK(i) = abs(V_RK(end)-V_exact);
    error_trap(i) = abs(V_trap(end)-V_exact);

end

% Initialize qualifying step sizes
h_accuracy_euler = NaN(size(tolerances));
h_accuracy_RK = NaN(size(tolerances));
h_accuracy_trap = NaN(size(tolerances));

% Find largest step size for each tolerance
for j = 1:length(tolerances)
    idx = error_euler <= tolerances(j);
    if any(idx)
        h_accuracy_euler(j) = max(h_accuracy(idx));
    end
    idx = error_RK <= tolerances(j);
    if any(idx)
        h_accuracy_RK(j) = max(h_accuracy(idx));
    end
    idx = error_trap <= tolerances(j);
    if any(idx)
        h_accuracy_trap(j) = max(h_accuracy(idx));
    end
end

% Calculate minimum local stability bounds
mu_T = mu(T);

h_stability_euler = 2/(delta + mu_T);
h_stability_RK = 2.7853/(delta + mu_T);

% Display results in table
h_accuracy_tbl = table(tolerances(:), ...
    h_accuracy_euler(:), ...
    h_accuracy_RK(:), ...
    h_accuracy_trap(:), ...
    'VariableNames', ...
    {'Tolerance','Euler','RK4','Trapezoidal'});

disp(results);

fprintf('Euler stability bound: %.4f years\n', ...
    h_stability_euler);

fprintf('RK4 stability bound: %.4f years\n', ...
    h_stability_RK);

% Plot results
figure;

loglog(tolerances,h_accuracy_euler,'b-o', ...
    'LineWidth',1.5);
hold on;

loglog(tolerances,h_accuracy_RK,'r-s', ...
    'LineWidth',1.5);

loglog(tolerances,h_accuracy_trap,'^-', ...
    'Color',[0.9290 0.6940 0.1250], ...
    'LineWidth',1.5);

yline(h_stability_euler,'b--','LineWidth',1.5);
yline(h_stability_RK,'r--','LineWidth',1.5);

xlabel('Error Tolerance ($)');
ylabel('Maximum Qualifying Step Size |h| (years)');

title(sprintf('Accuracy vs Stability: Gompertz, Age %d',x));

legend('Euler','RK4','Trapezoidal', ...
       'Euler Stability Bound','RK4 Stability Bound', ...
       'Location','best');

grid on;
hold off;
