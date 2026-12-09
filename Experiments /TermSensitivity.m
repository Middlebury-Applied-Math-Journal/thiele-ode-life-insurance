clc;
close all;
addpath('../SRC');
%%
%Parameters 
P = 2500; 
S = 100000;
delta = 0.04; 

%list of policy terms we will loops thorugh
T_vals =[10, 20, 30, 40]; 
%defining issue ages 
ages = [30 40 50 60];

%mortality params
A = 0.00022;
B = 2.7e-6;
c = 1.124;

%%
%Choose one method to compare how 
%reserves behave under different moryality assumptions 
% We will choose a desired h that the method 
% will perform under high accuracy
h_val = 0.01; %taken from our results from the previous sections

%mortality fxn 
mu_gomp = @(t) B*c.^(x+t);
mu_mak = @(t) A+B*c.^(x+t);

%initializing reserve value arrays
Gompertz_RK = zeros(length(ages), length(T_vals));
Makeham_RK = zeros(length(ages), length(T_vals));

%loop through ages to achieve all  lengths
for j = 1:length(ages)
    x=ages(j);
    %mortality fxn changes with age so needs to be in loop
    mu_gomp = @(t) B*c.^(x+t);
    mu_mak = @(t) A+B*c.^(x+t);

    for i = 1:length(T_vals)
        T = T_vals(i);
        N=T/abs(h_val);
        t= linspace(T,0, N+1);
        
        %initializing
        V_gomp= zeros(1, N+1);
        V_mak = zeros(1, N+1);
        
        %terminal condition array
        V_gomp(1) = S;
        V_mak(1) = S;
        
        % Solve using numerical methods
        for n = 1:N
            V_gomp(n+1) = my_RK_thiele(t(n),V_gomp(n),-h_val,delta,P,S,mu_gomp);
            V_mak(n+1) = my_RK_thiele(t(n),V_mak(n),-h_val,delta,P,S,mu_mak);
        end
    
        %save results at V(0) when policy was issued
        Gompertz_RK(j,i) = V_gomp(end);
        Makeham_RK(j,i) = V_mak(end);
   
    end
end

%create tables of results 
MakehamReserve_results = table(ages', Makeham_RK(:,1), ...
    Makeham_RK(:,2),Makeham_RK(:,3),Makeham_RK(:,1), ...
    'VariableNames', {'Issue Age', '10 years', '20 years', '30 years', '40 years'});
disp(MakehamReserve_results)

GompertzReserve_results = table(ages', Gompertz_RK(:,1), ...
    Gompertz_RK(:,2),Gompertz_RK(:,3),Gompertz_RK(:,1), ...
    'VariableNames', {'Issue Age', '10 years', '20 years', '30 years', '40 years'});
disp(GompertzReserve_results)


%plot these results 
figure;
colors = lines(length(T_vals));

% Gompertz
subplot(1,2,1);
hold on;

for i = 1:length(T_vals)
    plot(ages,Gompertz_RK(:,i),'-o', ...
        'Color',colors(i,:), ...
        'LineWidth',1.5, ...
        'DisplayName',sprintf('Term Length: %d years',T_vals(i)));
end

xlabel('Issue Age (Years)');
ylabel('Initial Reserve Value ($)');
title('Gompertz Mortality');
legend('Location','best');
ylim([-30000 50000]);
grid on;
hold off;

% Makeham
subplot(1,2,2);
hold on;

for i = 1:length(T_vals)
    plot(ages,Makeham_RK(:,i),'-o', ...
        'Color',colors(i,:), ...
        'LineWidth',1.5, ...
        'DisplayName',sprintf('Term Length: %d years',T_vals(i)));
end

xlabel('Issue Age (Years)');
ylabel('Initial Reserve Value ($)');
title('Makeham Mortality');
legend('Location','best');
ylim([-30000 50000]);
grid on;
hold off;

sgtitle('Reserve Values with Varying Issue Age and Policy Term')
%%
%plot reserve trajectory  trajectory 
%fixed 
T=20; 
h_val = 0.01;
N= T/h_val;
t=linspace(T,0,N+1);

Gompertz_reserves = zeros(length(ages), N+1);
Makeham_reserves = zeros(length(ages), N+1);

for j = 1:length(ages)
    x = ages(j);

    % setting up mortality functions
    mu_gomp = @(t) B*c.^(x+t);
    mu_mak = @(t) A+B*c.^(x+t);

    % Initializing reserves
    V_gomp = zeros(1,N+1);
    V_mak = zeros(1,N+1);

    % Setting up first reserve as Terminal condition  
    V_gomp(1) = S;
    V_mak(1) = S;

    % Solve numerically using RK4 (because most accurate method)
    for n = 1:N
        V_gomp(n+1) = my_RK_thiele(t(n),V_gomp(n),-h_val,delta,P,S,mu_gomp);
        V_mak(n+1) = my_RK_thiele(t(n),V_mak(n),-h_val,delta,P,S,mu_mak);

    end
    % Save reserves along all ages and step sizes 
    Gompertz_reserves(j,:) = V_gomp;
    Makeham_reserves(j,:) = V_mak;
end

%then plot this trajectory 
%use a subplot
figure;
colors = lines(length(ages));
line_styles = {':','--', '-', '-.'};

% Gompertz
subplot(1,2,1);
hold on;

for i = 1:length(ages)
    plot(t,Gompertz_reserves(i,:),'LineStyle', line_styles{i}, ...
        'Color',colors(i,:), ...
        'LineWidth',1.5, ...
        'DisplayName',sprintf('Issue Age: %d years',ages(i)));
end

xlabel('Time Since Policy was Issued (Years)');
ylabel('Reserve Value ($)');
title('Gompertz Mortality');
legend('Location','best');
xlim([0 T]);
ylim([10000 S]);
grid on;
hold off;

% Makeham
subplot(1,2,2);
hold on;

for i = 1:length(ages)
    plot(t,Makeham_reserves(i,:),'LineStyle', line_styles{i}, ...
        'Color',colors(i,:), ...
        'LineWidth',1.5, ...
        'DisplayName',sprintf('Issue Age: %d years',ages(i)));
end

xlabel('Time Since Policy was Issued (Years)');
ylabel('Reserve Value ($)');
title('Makeham Mortality');
legend('Location','best');
xlim([0 T]);
ylim([10000 S]);
grid on;
hold off;

sgtitle('Reserve Values During a 20 Year Policy Term')


    
%%
% commented out
% %Makeham Mortality
% 
% %list of policy ages we will loops thorugh
% T_vals =[10, 20, 30, 40]; 
% %defining age. held constant
% ages = [30 40 50 60];
% delta = 0.04;
% P = 2500; 
% S= 100000; 
% 
% %mortality parameters
% A = 0.00022;
% B = 2.7e-6;
% c = 1.124;
% 
% % constant h
% h_val = -0.5;
% 
% %mortality fxn 
% mu = @(t) A + B*c.^(x+t);
% 
% %define matrix to save values 
% Makeham_euler = zeros(length(ages), length(T_vals));
% Makeham_RK = zeros(length(ages), length(T_vals));
% Makeham_trap = zeros(length(ages), length(T_vals));
% Makeham_exact = zeros(length(ages), length(T_vals));
% 
% %loop through policy lengths
% for j = 1:length(ages)
%     x=ages(j);
%     %mortality fxn changes with age so needs to be in loop
%     mu = @(t) B*c.^(x+t);
%     for i = 1:length(T_vals)
%         T = T_vals(i);
%         N=T/abs(h_val);
%         t= linspace(T,0, N+1);
% 
%         %initializing
%         V_euler = zeros(1, N+1);
%         V_RK = zeros(1, N+1);
%         V_trap = zeros(1, N+1);
% 
%         %terminal condition array
%         V_euler(1) = S;
%         V_RK(1) = S;
%         V_trap(1) = S;
% 
%         % Solve using numerical methods
%         for n = 1:N
%             V_euler(n+1) = my_Euler_thiele(t(n),V_euler(n),h_val,delta,P,S,mu);
%             V_RK(n+1) = my_RK_thiele(t(n),V_RK(n),h_val,delta,P,S,mu);
%             V_trap(n+1) = my_trapezoidal_thiele(t(n),V_trap(n),h_val,delta,P,S,mu);
%         end
% 
%         %save results
%         Makeham_euler(j,i) = V_euler(end);
%         Makeham_RK(j,i) = V_RK(end);
%         Makeham_trap(j,i) = V_trap(end);
% 
%         %calculate refrence solution for Gompertz
%         I = @(t) exp(-delta*t -A*t - (B*c.^(x+t))/log(c));
%         full_int_mak = @(s) I(s).*(P-S*mu(s));
%         integral_sol_mak = integral(full_int_mak,0,T);
%         Makeham_exact(j,i) = (I(T)*S - integral_sol_mak)/I(0);
%     end
% end
% 
% %calculating errors
% Mak_error_euler = abs(Makeham_euler - Makeham_exact);
% Mak_error_RK = abs(Makeham_RK - Makeham_exact);
% Mak_error_trap = abs(Makeham_trap - Makeham_exact);
% 
% %%
% 
% %plotting as a subplot
% figure; 
% 
% age_styles = {'-', '--', ':', '-.'};
% subplot(1,2,1);
% hold on; 
% 
% for j=1:length(ages)
%     plot(T_vals, Gomp_error_euler(j,:), 'LineWidth',1.5, 'Color','b', ...
%         'LineStyle',age_styles{j}, 'DisplayName', sprintf('Euler at Age %d', ages(j)));
%     plot(T_vals, Gomp_error_RK(j,:), 'LineWidth',1.5, 'Color','r', ...
%         'LineStyle',age_styles{j},'DisplayName', sprintf('RK4 at Age %d', ages(j)));
%     plot(T_vals, Gomp_error_trap(j,:), 'LineWidth',1.5, 'Color','g', ...
%         'LineStyle',age_styles{j}, 'DisplayName', sprintf('Trapezoidal at Age %d', ages(j)));
% end
% 
% xlabel('Policy term length T in Years');
% ylabel('Absolute error in dollars');
% title('Policy Term length vs Absolute Error under Gompertz Mortality');
% legend('Location','best')
% set(gca,'YScale','log');
% grid on 
% 
% %Makeham 
% subplot(1,2,2);
% hold on;
% for j=1:length(ages)
%     plot(T_vals, Mak_error_euler(j,:), 'LineWidth',1.5, 'Color','b', ...
%         'LineStyle',age_styles{j}, 'DisplayName', sprintf('Euler at Age %d', ages(j)));
%     plot(T_vals, Mak_error_RK(j,:), 'LineWidth',1.5, 'Color','r', ...
%         'LineStyle',age_styles{j},'DisplayName', sprintf('RK4 at Age %d', ages(j)));
%     plot(T_vals, Mak_error_trap(j,:), 'LineWidth',1.5, 'Color','g', ...
%         'LineStyle',age_styles{j}, 'DisplayName', sprintf('Trapezoidal at Age %d', ages(j)));
% end
% 
% xlabel('Policy term length T in Years');
% ylabel('Absolute error in dollars');
% title('Policy Term length vs Absolute Error under Makeham Mortality');
% legend('Location','best')
% set(gca,'YScale','log');
% grid on 
% 
% sgtitle('Policy Term vs Absolute Error by Mortality Model');
% legend('Location','eastoutside');
% 
% 
% %%
% % Stability as policy length and Issue age changes 
% 
% % use same ages and T_vals
% % use same delta and mortality coefficients
% 
% StabilityBound_Euler = zeros(length(ages), length(T_vals));
% StabilityBound_RK = zeros(length(ages), length(T_vals));
% 
% for j = 1:length(ages)
%     x = ages(j);
%     for i = 1:length(T_vals)
%         T = T_vals(i);
%         mu_T = B*c^(x+T);
% 
%         StabilityBound_Euler(j,i) = 2/(delta + mu_T);
%         StabilityBound_RK(j,i)= 2.7853/(delta+mu_T);
%     end
% end
% 
% figure; 
% 
% subplot(1,2,1);
% plot(T_vals,StabilityBound_Euler','-' ,'LineWidth',1.5);
% xlabel('Policy Term in years');
% ylabel('Maximum Step Size in years');
% title('Stability Bound for ');
% legend('Age 30','Age 40','Age 50','Age 60');
% grid on;
% 
% subplot(1,2,2);
% plot(T_vals,StabilityBound_RK','-','LineWidth',1.5);
% xlabel('Length of Policy Term years');
% ylabel('Maximum Step Size in years');
% title('Stability Bound for RK4 ');
% legend('Age 30','Age 40','Age 50','Age 60');
% grid on;
% 
% sgtitle('Stability Bounds under Gompertz Mortality');
% 
% 
% 