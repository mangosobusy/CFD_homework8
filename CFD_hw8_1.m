% 一维 Euler 方程的 Roe 格式求解器（零阶重构 + 全离散）
% 计算 SOD 激波管问题，输出密度、速度、压力分布

clear; clc; close all;
gamma = 1.4;

% ========== 参数设置 ==========
nx = 200;                     % 网格数
dx = 1.0 / nx;                
x = linspace(dx/2, 1-dx/2, nx); 
CFL = 0.8;
t_end = 0.2;

% ========== 初始条件（SOD 激波管） ==========
rho0 = zeros(1,nx);
u0   = zeros(1,nx);
p0   = zeros(1,nx);
for i = 1:nx
    if x(i) < 0.5
        rho0(i) = 1.0;   u0(i) = 0.0;   p0(i) = 1.0;
    else
        rho0(i) = 0.125; u0(i) = 0.0;   p0(i) = 0.1;
    end
end

% ========== 调用 Roe 求解器 ==========
[rho, u, p] = RoeSolver(rho0, u0, p0, gamma, dx, CFL, t_end);

% ========== 绘图结果 ==========
figure('Position',[100 100 1200 400]);
subplot(1,3,1);
plot(x, rho, 'b-', 'LineWidth',1.5);
xlim([0,1]); ylim([0,1.2]); grid on;
xlabel('x'); ylabel('\rho'); title('密度分布 (t=0.2)');

subplot(1,3,2);
plot(x, u, 'r-', 'LineWidth',1.5);
xlim([0,1]); ylim([-0.2,1.2]); grid on;
xlabel('x'); ylabel('u'); title('速度分布 (t=0.2)');

subplot(1,3,3);
plot(x, p, 'g-', 'LineWidth',1.5);
xlim([0,1]); ylim([0,1.2]); grid on;
xlabel('x'); ylabel('p'); title('压力分布 (t=0.2)');

sgtitle('SOD 激波管问题（Roe 格式，200 网格）');

% ========== 内嵌 Roe 求解器函数 ==========
function [rho, u, p] = RoeSolver(rho0, u0, p0, gamma, dx, CFL, t_end)
    nx = length(rho0);
    % 初始守恒变量
    U = zeros(3, nx);
    for i = 1:nx
        U(:,i) = prim2cons([rho0(i); u0(i); p0(i)], gamma);
    end

    t = 0;
    while t < t_end
        a_max = 0;
        for i = 1:nx
            [r,ui,pr] = cons2prim(U(:,i), gamma);
            c = sqrt(gamma*pr/r);
            a_max = max(a_max, abs(ui)+c);
        end
        dt = CFL * dx / a_max;
        
        if t + dt > t_end
            dt = t_end - t;
        end
        
        U_new = U;
        for j = 2:nx-1
            UL = U(:,j-1); UR = U(:,j);
            FLR = roe_flux(UL, UR, gamma);
            UL2 = U(:,j); UR2 = U(:,j+1);
            FRR = roe_flux(UL2, UR2, gamma);
            U_new(:,j) = U(:,j) - (dt/dx)*(FRR - FLR);
        end
        % 零梯度边界条件
        U_new(:,1)  = U_new(:,2);
        U_new(:,nx) = U_new(:,nx-1);
        
        % 防止非物理解（密度、压力为正）
        for i = 1:nx
            U_new(1,i) = max(U_new(1,i), 1e-8);
            [~, ~, p_temp] = cons2prim(U_new(:,i), gamma);
            if p_temp < 1e-8
                rho = U_new(1,i);
                u = U_new(2,i)/rho;
                U_new(3,i) = (1e-8)/(gamma-1) + 0.5*rho*u^2;
            end
        end
        
        U = U_new;
        t = t + dt;
    end

    % 转换为原始变量
    rho = zeros(1,nx);
    u   = zeros(1,nx);
    p   = zeros(1,nx);
    for i = 1:nx
        [rho(i), u(i), p(i)] = cons2prim(U(:,i), gamma);
    end
end

function U = prim2cons(q, gamma)
    rho = max(q(1),1e-8); u = q(2); p = max(q(3),1e-8);
    E = p/((gamma-1)*rho) + 0.5*u^2;
    U = [rho; rho*u; rho*E];
end

function [rho,u,p] = cons2prim(U, gamma)
    rho = max(U(1),1e-8);
    u = U(2)/rho;
    E = U(3)/rho;
    p = max((gamma-1)*rho*(E-0.5*u^2), 1e-8);
end

function F = flux(U, gamma)
    rho = max(U(1),1e-8); ru = U(2); rE = U(3);
    u = ru/rho;
    p = max((gamma-1)*(rE-0.5*rho*u^2), 1e-8);
    F = [ru; ru*u + p; (rE + p)*u];
end

function F_roe = roe_flux(UL, UR, gamma)
    [rhoL, uL, pL] = cons2prim(UL, gamma);
    [rhoR, uR, pR] = cons2prim(UR, gamma);

    % Roe 平均
    sqL = sqrt(rhoL); sqR = sqrt(rhoR);
    rho_hat = sqL * sqR;
    u_hat = (sqL*uL + sqR*uR)/(sqL + sqR);
    HL = (UL(3) + pL)/rhoL;
    HR = (UR(3) + pR)/rhoR;
    H_hat = (sqL*HL + sqR*HR)/(sqL + sqR);
    tmp = H_hat - 0.5*u_hat^2;
    if tmp < 0 && abs(tmp) < 1e-6
        tmp = 0;
    end
    a_hat = sqrt(max((gamma-1)*tmp, 1e-8));

    % 特征值及绝对值
    lam1 = u_hat - a_hat; lam2 = u_hat; lam3 = u_hat + a_hat;
    abs_lam1 = abs(lam1); abs_lam2 = abs(lam2); abs_lam3 = abs(lam3);

    % 右特征向量
    R1 = [1; u_hat - a_hat; H_hat - u_hat*a_hat];
    R2 = [1; u_hat; 0.5*u_hat^2];
    R3 = [1; u_hat + a_hat; H_hat + u_hat*a_hat];

    % 左特征向量
    phi1 = 0.5*((gamma-1)*u_hat^2/(2*a_hat^2) + u_hat/a_hat);
    psi1 = -0.5*((gamma-1)*u_hat/a_hat^2 + 1/a_hat);
    chi1 = (gamma-1)/(2*a_hat^2);
    L1 = [phi1, psi1, chi1];

    phi2 = 0.5*(2 - (gamma-1)*u_hat^2/a_hat^2);
    psi2 = (gamma-1)*u_hat/a_hat^2;
    chi2 = -(gamma-1)/a_hat^2;
    L2 = [phi2, psi2, chi2];

    phi3 = 0.5*((gamma-1)*u_hat^2/(2*a_hat^2) - u_hat/a_hat);
    psi3 = -0.5*((gamma-1)*u_hat/a_hat^2 - 1/a_hat);
    chi3 = (gamma-1)/(2*a_hat^2);
    L3 = [phi3, psi3, chi3];

    dU = UR - UL;
    alpha1 = L1*dU; alpha2 = L2*dU; alpha3 = L3*dU;
    dissip = abs_lam1*alpha1*R1 + abs_lam2*alpha2*R2 + abs_lam3*alpha3*R3;
    F_roe = 0.5*(flux(UL,gamma) + flux(UR,gamma)) - 0.5*dissip;
end