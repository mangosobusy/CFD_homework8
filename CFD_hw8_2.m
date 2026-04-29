% ExpansionWave_Roe.m
% 膨胀激波问题：pL=29, pR=1, 需熵修正

clear; clc; close all;
gamma = 1.4;

% ========== 参数设置 ==========
nx = 200;
dx = 1.0 / nx;
x = linspace(dx/2, 1-dx/2, nx);
CFL = 0.4;          % 降低 CFL 数，避免振荡
t_end = 0.2;

% ========== 初始条件（pL=29） ==========
rho0 = zeros(1,nx);
u0   = zeros(1,nx);
p0   = zeros(1,nx);
for i = 1:nx
    if x(i) < 0.5
        rho0(i) = 5.0;
        u0(i)   = sqrt(1.4);
        p0(i)   = 29.0;
    else
        rho0(i) = 1.0;
        u0(i)   = 5 * sqrt(1.4);
        p0(i)   = 1.0;
    end
end

% ========== 计算（无 / 有熵修正） ==========
[rho_no, ~, ~] = RoeSolver(rho0, u0, p0, gamma, dx, CFL, t_end, false);
[rho_yes, ~, ~] = RoeSolver(rho0, u0, p0, gamma, dx, CFL, t_end, true);

% ========== 绘图 ==========
figure;
plot(x, rho_no, 'r-', 'LineWidth',1.5, 'DisplayName','无熵修正'); hold on;
plot(x, rho_yes, 'b--', 'LineWidth',1.5, 'DisplayName','有熵修正');
xlim([0,1]); ylim([0,6]); grid on;
xlabel('x'); ylabel('\rho');
title('膨胀激波问题密度对比 (p_L=29, CFL=0.4, 相对熵修正)');
legend('Location','best');

% ========== 带相对熵修正的 Roe 求解器 ==========
function [rho, u, p] = RoeSolver(rho0, u0, p0, gamma, dx, CFL, t_end, entropy_fix)
    nx = length(rho0);
    U = zeros(3, nx);
    for i = 1:nx
        U(:,i) = prim2cons([rho0(i); u0(i); p0(i)], gamma);
    end
    t = 0;
    while t < t_end
        a_max = 0;
        for i = 1:nx
            [r, ui, pr] = cons2prim(U(:,i), gamma);
            c = sqrt(gamma*pr / max(r,1e-8));
            a_max = max(a_max, abs(ui) + c);
        end
        dt = CFL * dx / a_max;
        if t+dt > t_end; dt = t_end - t; end
        U_new = U;
        for j = 2:nx-1
            UL = U(:,j-1); UR = U(:,j);
            FLR = roe_flux(UL, UR, gamma, entropy_fix);
            UL2 = U(:,j); UR2 = U(:,j+1);
            FRR = roe_flux(UL2, UR2, gamma, entropy_fix);
            U_new(:,j) = U(:,j) - (dt/dx)*(FRR - FLR);
        end
        U_new(:,1) = U_new(:,2);
        U_new(:,nx) = U_new(:,nx-1);
        for i = 1:nx
            U_new(1,i) = max(U_new(1,i), 1e-8);
            [~,~,pt] = cons2prim(U_new(:,i), gamma);
            if pt < 1e-8
                rho = U_new(1,i);
                u = U_new(2,i)/rho;
                U_new(3,i) = (1e-8)/(gamma-1) + 0.5*rho*u^2;
            end
        end
        U = U_new;
        t = t + dt;
    end
    rho = zeros(1,nx); u = zeros(1,nx); p = zeros(1,nx);
    for i = 1:nx
        [rho(i), u(i), p(i)] = cons2prim(U(:,i), gamma);
    end
end

function U = prim2cons(q,gamma)
    rho = max(q(1),1e-8); u = q(2); p = max(q(3),1e-8);
    E = p/((gamma-1)*rho) + 0.5*u^2;
    U = [rho; rho*u; rho*E];
end

function [rho,u,p] = cons2prim(U,gamma)
    rho = max(U(1),1e-8);
    u = U(2)/rho;
    E = U(3)/rho;
    p = max((gamma-1)*rho*(E-0.5*u^2), 1e-8);
end

function F = flux(U,gamma)
    rho = max(U(1),1e-8); ru = U(2); rE = U(3);
    u = ru/rho;
    p = max((gamma-1)*(rE-0.5*rho*u^2), 1e-8);
    F = [ru; ru*u+p; (rE+p)*u];
end

function F_roe = roe_flux(UL,UR,gamma,entropy_fix)
    [rhoL,uL,pL] = cons2prim(UL,gamma);
    [rhoR,uR,pR] = cons2prim(UR,gamma);
    sqL = sqrt(rhoL); sqR = sqrt(rhoR);
    rho_hat = sqL*sqR;
    u_hat = (sqL*uL + sqR*uR)/(sqL+sqR);
    HL = (UL(3)+pL)/rhoL;
    HR = (UR(3)+pR)/rhoR;
    H_hat = (sqL*HL + sqR*HR)/(sqL+sqR);
    tmp = H_hat - 0.5*u_hat^2;
    if tmp<0 && abs(tmp)<1e-6; tmp=0; end
    a_hat = sqrt(max((gamma-1)*tmp,1e-8));

    lam1 = u_hat - a_hat;
    lam2 = u_hat;
    lam3 = u_hat + a_hat;

    % === 相对熵修正：阈值 = 0.1 * a_hat ===
    eps_rel = 0.1;   % 相对系数
    if entropy_fix
        threshold = eps_rel * a_hat;
        abs_lam1 = (abs(lam1) >= threshold) * abs(lam1) + (abs(lam1) < threshold) * (lam1^2 + threshold^2)/(2*threshold);
        abs_lam2 = (abs(lam2) >= threshold) * abs(lam2) + (abs(lam2) < threshold) * (lam2^2 + threshold^2)/(2*threshold);
        abs_lam3 = (abs(lam3) >= threshold) * abs(lam3) + (abs(lam3) < threshold) * (lam3^2 + threshold^2)/(2*threshold);
    else
        abs_lam1 = abs(lam1);
        abs_lam2 = abs(lam2);
        abs_lam3 = abs(lam3);
    end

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