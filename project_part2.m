clear all; 
close all;

% NARX_PROJ IMPLEMENTATION 

load('arxdata_5.mat'); 
y_id = id.y;
u_id = id.u;


y_val = val.y;
u_val = val.u;

na = 2;
nb = 2;
nk = 1;

m = 2;  % grad polinom NARX

start_calc = max(na, nb + nk - 1) + 1; %primul esantion de aplicare 
%% Matricile regresorilor 
%pentru identificare


Phi_id = [];

for k = start_calc : length(y_id)
    vector_deRegresori = 1;
    
    for i = 1:na
        vector_deRegresori = [vector_deRegresori, y_id(k-i)];
    end
    
    for j = 0:nb-1
        vector_deRegresori = [vector_deRegresori, u_id(k-nk-j)];
    end
    
    % termenii de grad m=2 conform formulei polinomiale
    linie = [];
    for i = 1:length(vector_deRegresori)
        for j = i:length(vector_deRegresori)
            linie = [linie, vector_deRegresori(i) * vector_deRegresori(j)];
        end
    end
    
    Phi_id = [Phi_id; linie];
end

% Iesirea tinta si calculul prin LSM(least square meth)
Y_referinta = y_id(start_calc:end);

theta = Phi_id \ Y_referinta;

% Predictie pe identificare 
y_p_id = [y_id(1:start_calc-1); Phi_id * theta];

% mat pentru validare
Phi_val = [];


for k = start_calc : length(y_val)
    vectr_val = 1; %vectorul de regresori pt validare corespunzator

    idx_y = k-1 : -1 : k-na;
    idx_u = k-nk : -1 : k-nk-nb+1;
    vectr_val = [1, y_val(idx_y)', u_val(idx_u)'];
    
    ln = [];% contruirea termenilor neliniari din formula
    for i = 1:length(vectr_val), for j = i:length(vectr_val), ln = [ln, vectr_val(i)*vectr_val(j)]; 
    end;
    end
    Phi_val = [Phi_val; ln];
end

%testare model pe predictie si simulare
y_p_val = [y_val(1:start_calc-1); Phi_val * theta];

y_s_id = f_simulare(u_id, y_id, na, nb, nk, theta);

y_s_val = f_simulare(u_val, y_val, na, nb, nk, theta);

%valorilor de mse
mse_p_id = mean((y_id - y_p_id).^2);mse_s_id = mean((y_id - y_s_id).^2);

mse_p_val = mean((y_val - y_p_val).^2);
mse_s_val = mean((y_val - y_s_val).^2);

figure; 
plot(y_p_val, 'b'); 
hold on; 
plot(y_s_val, 'r--');
title( 'Predictie vs Simulare pe setul de validare');
legend('1 Predictie', 'Simumalre'); 
grid on;



figure; 
plot(y_id, 'k'); 
hold on; 
plot(y_p_id, 'b--');
title(['2 Predictie-identificare cu val MSE: ', num2str(mse_p_id)]);
grid on;

figure; 
plot(y_id, 'k'); 
hold on;
plot(y_s_id, 'r--');
title(['3 Simulare-Identificare cu val MSE: ', num2str(mse_s_id)]);
grid on;

figure; 
plot(y_val, 'k');
hold on; 
plot(y_s_val, 'r--');
title(['4 Simulare-Validare cu val MSE: ', num2str(mse_s_val)]);
grid on;

figure; 
stem([mse_p_id, mse_p_val, mse_s_id, mse_s_val], 'filled');
xticks(1:4);
xticklabels({'p-Id','p-Val','s-Id','s-Val'});
title('5 Comparatie  valori erori MSE');
grid on;

figure; 
plot(y_val, 'k'); hold on; 
plot(y_p_val, 'b--'); plot(y_s_val, 'r');
title('6 Comparatie Finala (Date masurate vs Pred vs Sim)');
legend('Date reale', 'Pred', 'Sim');
grid on;

%simulare in bucla inchisa 
function y_sim = f_simulare(u, y_data, na, nb, nk, theta)
    N = length(u);
    y_sim = zeros(N, 1); 
    
    start_calc = max(na, nb + nk - 1);
    y_sim(1:start_calc) = y_data(1:start_calc); 
    
    for k = start_calc + 1 : N
        % Construim vectorul liniar pas cu pas
        vectr_regres = 1;
        for i = 1:na
            vectr_regres = [vectr_regres, y_sim(k-i)];
        end
        for j = 0:nb-1
            vectr_regres = [vectr_regres, u(k-nk-j)]; 
        end
        
        linie = [];
        for i = 1:length(vectr_regres)
            for j = i:length(vectr_regres)
                linie = [linie, vectr_regres(i) * vectr_regres(j)];
            end
        end
        
        % val curenta
        y_sim(k) = linie * theta;
    end
end