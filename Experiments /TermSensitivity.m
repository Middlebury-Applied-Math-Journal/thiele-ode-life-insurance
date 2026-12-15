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


    
