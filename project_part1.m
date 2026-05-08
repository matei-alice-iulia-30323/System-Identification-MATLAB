clear; clc; close all;

load('proj_fit_23.mat');  

m = 3;

[X1_id, X2_id] = meshgrid(id.X{1}, id.X{2});
x1 = X1_id(:);
x2 = X2_id(:);
y  = id.Y(:);

E = [];
for d = 0:m
    for a = 0:d
        b = d - a;
        E = [E; a b];   
    end
end
k = size(E,1);  

Phi = zeros(numel(x1), k);
for j = 1:k
    a = E(j,1); b = E(j,2);
    Phi(:,j) = (x1.^a).*(x2.^b);
end

theta = Phi \ y;

[X1_v, X2_v] = meshgrid(val.X{1}, val.X{2});
x1v = X1_v(:);
x2v = X2_v(:);

Phi_v = zeros(numel(x1v), k);
for j = 1:k
    a = E(j,1); b = E(j,2);
    Phi_v(:,j) = (x1v.^a).*(x2v.^b);
end
%% 
yhat_v = Phi_v * theta;
Yhat_v = reshape(yhat_v, size(val.Y));   

figure; 
mesh(X1_v, X2_v, val.Y); grid on; 
title('VAL - suprafata reala'); xlabel('x1'); ylabel('x2'); zlabel('y');

figure;
mesh(X1_v, X2_v, Yhat_v); grid on; 
title(sprintf('VAL - suprafata aproximata (m=%d)', m));
xlabel('x1'); ylabel('x2'); zlabel('y');

deglist = 0:6;
rm = zeros(size(deglist));
for t = 1:numel(deglist)
    mm = deglist(t);

    Ee = [];
    for d = 0:mm
        for a = 0:d
            Ee = [Ee; a, d-a];
        end
    end

    Phid = zeros(numel(x1), size(Ee,1));
    for j = 1:size(Ee,1)
        Phid(:,j) = (x1.^Ee(j,1)).*(x2.^Ee(j,2));
    end
    the = Phid \ y;

    Phiv = zeros(numel(x1v), size(Ee,1));
    for j = 1:size(Ee,1)
        Phiv(:,j) = (x1v.^Ee(j,1)).*(x2v.^Ee(j,2));
    end
    yh = Phiv * the;

    yy = val.Y(:);
    rm(t) = sqrt(mean((yy - yh).^2));
end

figure;
plot(deglist, rm, '-o'); grid on;
xlabel('m'); ylabel('RMSE pe VAL');
title('RMSE vs. gradul polinomului');