%% 光子晶体电场分布计算（单文件实现）
clear all; close all; clc;

%% 物理常数
c = 3e8;         % 光速 (m/s)
e0 = 8.854e-12;  % 真空介电常数 (F/m)
u0 = 4*pi*1e-7;  % 真空磁导率 (H/m)

%% 材料参数设置
q = 5;  % 损耗/增益系数
n_A = 1.55 + 1i*0.01*q;   % A层折射率 (9-BCMU)
n_B = 2.3 - 1i*0.01*q;    % B层折射率 (TiO2)
n_A1 = 1.55 - 1i*0.01*q;  % A'层折射率
n_B1 = 2.3 + 1i*0.01*q;   % B'层折射率

lambda0 = 10.46e-6;  % 中心波长 (m)
d_A = lambda0/(4*real(n_A));  % A层厚度
d_B = lambda0/(4*real(n_B));  % B层厚度
d_A1 = lambda0/(4*real(n_A1)); % A'层厚度
d_B1 = lambda0/(4*real(n_B1)); % B'层厚度
d_C = 100e-9;        % WSM层厚度 (100 nm)

%% 结构参数
M = 6;  % (AB)^M周期数
N = 6;  % (B'A')^N周期数
polarization = 'TM'; % 极化方式

%% WSM参数 (简化模型)
% f=22.18 THz
eps_eff = 0 + 1i*0.87;  % ENZ频点等效介电常数
eps_d = -20+1i*0.43;            % 对角项
eps_a = 19.97;            % 非对角项

% % f=35.09 THz
% eps_eff = 0 + 1i*312.4;  % ENZ频点等效介电常数
% eps_d = 0+1i*0.51;            % 对角项
% eps_a = 12.63;            % 非对角项

% % f=25 THz
% eps_eff = 11.27 + 1i*1.43;  % ENZ频点等效介电常数
% eps_d = -12.94+1i*0.4;            % 对角项
% eps_a = 17.75;            % 非对角项
%% 计算参数设置
target_freq = 22.18e12; % ENZ频率 (22.18 THz)
theta_deg = 10;       % 入射角度 (GH位移突变点)
omega = 2*pi*target_freq;
theta = deg2rad(theta_deg);

%% 构建结构层
layers = [];
% (AB)^M结构
for m = 1:M
    layers = [layers, struct('n', n_A, 'd', d_A, 'name', 'A')];
    layers = [layers, struct('n', n_B, 'd', d_B, 'name', 'B')];
end
% WSM层
layers = [layers, struct('n', sqrt(eps_eff), 'd', d_C, 'name', 'WSM')];
% (B'A')^N结构
for n = 1:N
    layers = [layers, struct('n', n_B1, 'd', d_B1, 'name', 'B''')];
    layers = [layers, struct('n', n_A1, 'd', d_A1, 'name', 'A''')];
end

%% 计算电场分布
k0 = omega/c;
kx = k0*sin(theta);

% 初始化
total_thickness = sum([layers.d]);
z = linspace(0, total_thickness, 5000);  % 高分辨率采样
E = zeros(size(z));
H = zeros(size(z));
M_total = eye(2);  % 传输矩阵初始化

current_z = 0;
for layer_idx = 1:length(layers)
    layer = layers(layer_idx);
    z_start = current_z;
    z_end = current_z + layer.d;
    z_range = (z >= z_start) & (z <= z_end);
    z_local = z(z_range) - z_start;
    
    % 计算层参数
    if strcmp(layer.name, 'WSM')
        % WSM层特殊处理
        kz = sqrt(eps_eff*k0^2 - kx^2);
        eta = sqrt(eps_eff/u0)*sqrt(1 - (kx^2)/(eps_eff*k0^2));
        
        % WSM传输矩阵 (含非对角项eps_a)
        M_layer = [cos(kz*layer.d) + (kx*eps_a)/(kz*eps_d)*sin(kz*layer.d), ...
                  -1i/eta*(1 + (kx*eps_a/(kz*eps_d)^2)*sin(kz*layer.d)); ...
                  -1i*eta*sin(kz*layer.d), ...
                  cos(kz*layer.d) - (kx*eps_a)/(kz*eps_d)*sin(kz*layer.d)];
    else
        % 常规层处理
        kz = sqrt(layer.n^2*k0^2 - kx^2);
        if strcmp(polarization, 'TM')
            eta = sqrt(e0/u0)*sqrt(layer.n^2 - sin(theta)^2)/layer.n^2;
        else
            eta = sqrt(e0/u0)*sqrt(layer.n^2 - sin(theta)^2);
        end
        M_layer = [cos(kz*layer.d), -1i*sin(kz*layer.d)/eta; ...
                  -1i*eta*sin(kz*layer.d), cos(kz*layer.d)];
    end
    
    % 计算层内场分布
    if layer_idx == 1
        % 第一层：入射场归一化
        E(z_range) = cos(kz*z_local);
        H(z_range) = -1i*eta*sin(kz*z_local);
    else
        % 后续层：基于传输矩阵计算
        E(z_range) = M_total(1,1)*cos(kz*z_local) + M_total(1,2)*(-1i*eta*sin(kz*z_local));
        H(z_range) = M_total(2,1)*cos(kz*z_local) + M_total(2,2)*(-1i*eta*sin(kz*z_local));
    end
    
    % 更新传输矩阵
    M_total = M_total * M_layer;
    current_z = z_end;
end
% 正反入射
direction='F';                          %入射方向，前向F，后向B，这里已经设置成了F，前向
if direction=='F'
    layers=layers;
end
if direction=='B'
    layers=layers(length(layers):-1:1);     %length(layer)=10，如果前面的direction='B'，layer =EDCDCDCDCB
end
%% 绘制电场分布图
figure('Position', [100,100,800,400]);

% 先绘制各层背景
current_z = 0;
for i = 1:length(layers)
    layer = layers(i);
    z_end = current_z + layer.d;
    
    % 设置不同层的颜色
    if contains(layer.name, 'A')
        facecolor = [0.7 0.7 1]; % A层-浅蓝
    elseif contains(layer.name, 'B')
        facecolor = [1 0.7 0.7]; % B层-浅红
    else
        facecolor = [0.7 1 0.7]; % WSM层-浅绿
    end
    
    rectangle('Position', [current_z*1e6, 0, layer.d*1e6, max(abs(E).^2)*1.1], ...
             'FaceColor', facecolor, 'EdgeColor', 'none');
    current_z = z_end;
end

% 绘制电场强度曲线
hold on;
plot(z*1e6, abs(E).^2, 'LineWidth', 2, 'Color', 'b');

% 图表标注
xlabel('Position (μm)', 'FontSize', 12);
ylabel('Normalized |E|^2', 'FontSize', 12);
title('Electric Field Distribution in PT-Symmetric Photonic Crystal', 'FontSize', 14);
legend('|E|^2', 'Location', 'northeast');
grid on;
set(gca, 'Layer', 'top'); % 确保网格在填充层上方

% 标记关键层
text(0.2, max(abs(E).^2)*0.9, '(AB)^6', 'FontSize', 10);
text(total_thickness*1e6/2, max(abs(E).^2)*0.9, 'WSM', 'FontSize', 10);
text(total_thickness*1e6-2, max(abs(E).^2)*0.9, '(B''A'')^6', 'FontSize', 10);

% 设置坐标轴范围
xlim([0 total_thickness*1e6]);
% ylim([0 max(abs(E).^2)*1.1]);
% ylim([0 2]);