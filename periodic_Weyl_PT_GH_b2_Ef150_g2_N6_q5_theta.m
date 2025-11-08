clear all;
close all;
clc;

% 物理常数
c = 3e8; % 光速 (m/s)
e0 = 8.854e-12; % 真空介电常数 (F/m)
u0 = 4*pi*1e-7; % 真空磁导率 (H/m)
hbar = 1.0545718e-34; % 约化普朗克常数 (J·s)
e = 1.602e-19; % 电子电荷 (C)
kB = 1.380649e-23; % 玻尔兹曼常数 (J/K)

% 材料参数
q=5;
n_A = 1.55+1i*0.01*q; % 9-BCMU折射率 (近似值)
n_B = 2.3-1i*0.01*q; % TiO2折射率 (近似值)
n_A1 = 1.55-1i*0.01*q; % 9-BCMU折射率 (近似值)
n_B1 = 2.3+1i*0.01*q; % TiO2折射率 (近似值)
lambda0 = 10.46e-6; % 中心波长 (m)
f0=c/lambda0/1e12;% 中心频率 (THz)
d_A = lambda0/(4*real(n_A)); % MgF2层厚度 (m)
d_B = lambda0/(4*real(n_B)); % ZnS层厚度 (m)
d_A1 = lambda0/(4*real(n_A1)); % MgF2层厚度 (m)
d_B1 = lambda0/(4*real(n_B1)); % ZnS层厚度 (m)
d_C = 100e-9; % WSM层厚度100 (nm)

% WSM参数 (来自论文)
eps_b = 6.2; % 背景介电常数
g = 2; % Weyl节点对数
b = 2e9; % Weyl节点分离 (m^-1)
vF = 8.3e4; % 费米速度 (m/s)
Ef = 150e-3*e; % 费米能量 (J)
tau = 1000e-15; % 驰豫时间 (s)
T = 300; % 温度 (K)
Ec = 3*Ef; % 截止能量 (J)

% 结构参数
M = 6; % (AB)^M 的周期数
N = 6; % (BA)^N 的周期数
polarization = 'TM'; % 极化方式 ('TM' 或 'TE')

% 角度和频率范围
theta_min = 0; % 最小入射角 (度)
theta_max = 50; % 最大入射角 (度)
num_theta = 501; % 角度采样点数
theta = linspace(theta_min, theta_max, num_theta);

f_min = 20e12; % 130 THz
f_max = 40e12; % 220 THz
num_freq = 20001; % 频率采样点数
freq = linspace(f_min, f_max, num_freq);
omega = 2*pi*freq;

% 初始化透射率矩阵
T_matrix_f = zeros(num_theta, num_freq);
T_matrix_b = zeros(num_theta, num_freq);
% 初始化反射率矩阵
R_matrix_f = zeros(num_theta, num_freq);
R_matrix_b = zeros(num_theta, num_freq);
% 初始化相位矩阵
phase_matrix_f = zeros(num_theta, num_freq);
phase_matrix_b = zeros(num_theta, num_freq);
phase_matrix_t = zeros(num_theta, num_freq);
% 初始化电导率存储数组
% 初始化GH位移矩阵
GH_matrix_f = zeros(num_theta, num_freq); 
GH_matrix_b = zeros(num_theta, num_freq); 

sigma_real_array = zeros(1, num_freq);
sigma_imag_array = zeros(1, num_freq);

% 初始化有效介电常数存储数组
eps_eff_real = zeros(1, num_freq);
eps_eff_imag = zeros(1, num_freq);
eps_d_real = zeros(1, num_freq);
eps_d_imag = zeros(1, num_freq);
eps_a_array = zeros(1, num_freq);

% 主循环计算每个角度和频率点
for f_idx = 1:num_freq
    % 计算WSM参数
    current_omega = omega(f_idx);
    
    % 计算WSM电导率 (公式7)
    kf = Ef/(hbar*vF);
    Omega = hbar*(current_omega + 1i/tau)/Ef;
    zeta_c = Ec/Ef;
    beta = Ef/(kB*T);
    
    G_Omega_2 = (sinh(Omega*beta/2))/(cosh(beta) + cosh(Omega*beta/2));   %(公式8)
    
    % 第一项：实部
    sigma_real = (e^2*g*kf/(24*pi*hbar)) * Omega * real(G_Omega_2);
    % 第二项：虚部
    sigma_imag_second_term = (e^2*g*kf/(24*pi^2*hbar)) * (4/Omega + (4*pi^2/(3*Omega))*(kB*T/Ef)^2);
    % 第三项：积分项 (虚部)
    integral_term = 0;
    zeta_values = linspace(0, zeta_c, 1000);
    d_zeta = zeta_c / length(zeta_values);

    for zeta = zeta_values
      if abs(Omega^2 - 4*zeta^2) > 1e-10
         G_zeta = (sinh(zeta*beta))/(cosh(beta) + cosh(zeta*beta));
         integrand = (G_zeta - G_Omega_2) / (Omega^2 - 4*zeta^2) * zeta;
            integral_term = integral_term + integrand * d_zeta;
      end
    end

    sigma_imag_integral_term = (e^2*g*kf*Omega/(3*pi^2*hbar)) * integral_term;
    sigma_imag = sigma_imag_second_term + sigma_imag_integral_term;

    sigma_real_array(f_idx) = sigma_real;
    sigma_imag_array(f_idx) = sigma_imag;
    
    % 计算WSM介电常数 (公式5-6,9)
    eps_d = eps_b + 1i*sigma_real/(e0*current_omega) - sigma_imag/(e0*current_omega);
    eps_a = (b*e^2)/(2*e0*pi^2*hbar*current_omega);
    eps_eff = (eps_d^2 - eps_a^2)/eps_d; % 等效介电常数 (公式9)
    
    % 存储结果
    eps_eff_real(f_idx) = real(eps_eff);
    eps_eff_imag(f_idx) = imag(eps_eff);
    eps_d_real(f_idx) = real(eps_d);
    eps_d_imag(f_idx) = imag(eps_d);
    eps_a_array(f_idx) = eps_a;
    
    for t_idx = 1:num_theta
        current_theta = theta(t_idx);
        
        % 计算波矢分量
        k0 = current_omega/c;
        kx = k0 * sind(current_theta);
        
        % 计算A层的传输矩阵
        kz_A = k0 * sqrt(n_A^2 - sind(current_theta)^2);
        if strcmp(polarization, 'TM')
            eta_A = sqrt(e0 / u0) * sqrt(n_A^2 - sind(current_theta)^2) / n_A^2;
        else
            eta_A = sqrt(e0 / u0) * sqrt(n_A^2 - sind(current_theta)^2);
        end
        MA = [cos(kz_A * d_A), -1i * sin(kz_A * d_A) / eta_A;
             -1i * eta_A * sin(kz_A * d_A), cos(kz_A * d_A)];
        
        % 计算B层的传输矩阵
        kz_B = k0 * sqrt(n_B^2 - sind(current_theta)^2);
        if strcmp(polarization, 'TM')
            eta_B = sqrt(e0 / u0) * sqrt(n_B^2 - sind(current_theta)^2) / n_B^2;
        else
            eta_B = sqrt(e0 / u0) * sqrt(n_B^2 - sind(current_theta)^2);
        end
        MB = [cos(kz_B * d_B), -1i * sin(kz_B * d_B) / eta_B;
             -1i * eta_B * sin(kz_B * d_B), cos(kz_B * d_B)];
        
        % 计算A1层的传输矩阵
        kz_A1 = k0 * sqrt(n_A1^2 - sind(current_theta)^2);
        if strcmp(polarization, 'TM')
            eta_A1 = sqrt(e0 / u0) * sqrt(n_A1^2 - sind(current_theta)^2) / n_A1^2;
        else
            eta_A1 = sqrt(e0 / u0) * sqrt(n_A1^2 - sind(current_theta)^2);
        end
        MA1 = [cos(kz_A1 * d_A1), -1i * sin(kz_A1 * d_A1) / eta_A1;
             -1i * eta_A1 * sin(kz_A1 * d_A1), cos(kz_A1 * d_A1)];
        
        % 计算B1层的传输矩阵
        kz_B1 = k0 * sqrt(n_B1^2 - sind(current_theta)^2);
        if strcmp(polarization, 'TM')
            eta_B1 = sqrt(e0 / u0) * sqrt(n_B1^2 - sind(current_theta)^2) / n_B1^2;
        else
            eta_B1 = sqrt(e0 / u0) * sqrt(n_B1^2 - sind(current_theta)^2);
        end
        MB1 = [cos(kz_B1 * d_B1), -1i * sin(kz_B1 * d_B1) / eta_B1;
             -1i * eta_B1 * sin(kz_B1 * d_B1), cos(kz_B1 * d_B1)];
         
        % 计算WSM层的传输矩阵 (公式10)
        kc = sqrt(eps_eff)*current_omega/c;
        kcz = sqrt(kc^2 - kx^2);
        theta_c = asind(kx/kc);
        
        if strcmp(polarization, 'TM')
            eta_c = sqrt(e0*eps_eff/u0) * cosd(theta_c) / real(eps_eff);
        else
            eta_c = sqrt(e0*eps_eff/u0) * cosd(theta_c);
        end
        
        MWSM = [cos(kcz*d_C) + (kx*eps_a)/(kcz*eps_d)*sin(kcz*d_C), ...
               -1i/eta_c*(1 + (kx*eps_a/(kcz*eps_d))^2)*sin(kcz*d_C); ...
               -1i*eta_c*sin(kcz*d_C), ...
               cos(kcz*d_C) - (kx*eps_a)/(kcz*eps_d)*sin(kcz*d_C)];
        
        % 计算总传输矩阵
        M_AB = MA * MB;
        M_ABM = M_AB^M;
        M_B1A1 = MB1 * MA1;
        M_B1A1N = M_B1A1^N;

        M_BA = MB * MA;
        M_BAM = M_BA^M;
        M_A1B1 = MA1* MB1;
        M_A1B1N = M_A1B1^N;
        % 计算透射系数
        if strcmp(polarization, 'TM')
            eta_air = sqrt(e0 / u0) * cosd(current_theta) / 1^2;
        else
            eta_air = sqrt(e0 / u0) * cosd(current_theta);
        end
        % 正向入射       
        M_total_f = M_ABM * MWSM * M_B1A1N;        
        t_f = 2 * eta_air / (M_total_f(1,1) * eta_air + M_total_f(1,2) * eta_air^2 + M_total_f(2,1) + M_total_f(2,2) * eta_air);
        T_matrix_f(t_idx, f_idx) = abs(t_f)^2 * real(eta_air / (sqrt(e0 / u0) * cosd(current_theta)));
        % 计算反射系数
        denom_f = (M_total_f(1,1) + M_total_f(1,2)*eta_air)*eta_air + (M_total_f(2,1) + M_total_f(2,2)*eta_air);
        r_f = ((M_total_f(2,1) + M_total_f(2,2)*eta_air) - eta_air*(M_total_f(1,1) + M_total_f(1,2)*eta_air)) / denom_f;
        R_matrix_f(t_idx, f_idx) = abs(r_f)^2;
        phase_matrix_f(t_idx, f_idx) = angle(r_f); % 计算反射系数的相位（弧度）
        phase_matrix_tf(t_idx, f_idx) = angle(t_f); % 计算反射系数的相位（弧度）
        % 反向入射       
        M_total_b = M_A1B1N * MWSM * M_BAM;        
        t_b = 2 * eta_air / (M_total_b(1,1) * eta_air + M_total_b(1,2) * eta_air^2 + M_total_b(2,1) + M_total_b(2,2) * eta_air);
        T_matrix_b(t_idx, f_idx) = abs(t_b)^2 * real(eta_air / (sqrt(e0 / u0) * cosd(current_theta)));
        % 计算反射系数
        denom_b = (M_total_b(1,1) + M_total_b(1,2)*eta_air)*eta_air + (M_total_b(2,1) + M_total_b(2,2)*eta_air);
        r_b = ((M_total_b(2,1) + M_total_b(2,2)*eta_air) - eta_air*(M_total_b(1,1) + M_total_b(1,2)*eta_air)) / denom_b;
        R_matrix_b(t_idx, f_idx) = abs(r_b)^2;
        phase_matrix_b(t_idx, f_idx) = angle(r_b); % 计算反射系数的相位（弧度）
        phase_matrix_tb(t_idx, f_idx) = angle(t_b); % 计算反射系数的相位（弧度）
    end
    % 显示进度
    if mod(f_idx, 50) == 0
        fprintf('已完成 %.1f%% 的频率计算\n', f_idx/num_freq*100);
    end
end
save ("periodic_Weyl_PT_GH_b2_Ef150_g2_N6_q5_theta");

%% GH shift_f 计算
lambda = c./freq; % Wavelength in meters
k0 = 2*pi./lambda; % Wave number in vacuum
% for t_idx=1:num_theta-1
%    
%  for f_idx=1:num_freq-1
%     dpphir(f_idx)=phase_matrix(t_idx,f_idx+1)-phase_matrix(t_idx,f_idx);                         %-d(phi)/sin(theta)/d(k)
%     dtheta(t_idx)=(theta(t_idx+1)-theta(t_idx))*(pi/180); 
%    
%     GH_matrix(t_idx,f_idx)=-dpphir(f_idx)/2/pi/dtheta(t_idx)/lambda(f_idx);
%  end
% end
%     GH_matrix(num_theta,:)=GH_matrix(num_theta-1,:);   
%     GH_matrix(:,num_freq)=GH_matrix(:,num_freq-1);  
GH_matrix_f = zeros(num_theta, num_freq);
for t_idx = 1:num_theta
    current_theta = theta(t_idx); % in degrees
    theta_rad = deg2rad(current_theta); % convert to radians
    
    for f_idx = 1:num_freq
        % Calculate kx component (parallel to interface)
        kx = k0(f_idx) * sin(theta_rad);
        
        % Calculate phase derivative numerically
        if f_idx == 1
            % Forward difference for first point
            dphi_f = phase_matrix_f(t_idx, f_idx+1) - phase_matrix_f(t_idx, f_idx);
            dkx_f = k0(f_idx+1)*sin(theta_rad) - kx;
        elseif f_idx == num_freq
            % Backward difference for last point
            dphi_f = phase_matrix_f(t_idx, f_idx) - phase_matrix_f(t_idx, f_idx-1);
            dkx_f = kx - k0(f_idx-1)*sin(theta_rad);
        else
            % Central difference for interior points
            dphi_f = phase_matrix_f(t_idx, f_idx+1) - phase_matrix_f(t_idx, f_idx-1);
            dkx_f = k0(f_idx+1)*sin(theta_rad) - k0(f_idx-1)*sin(theta_rad);
        end
        
        % Calculate GH shift according to formula (1)
        if dkx_f ~= 0
            GH_matrix_f(t_idx, f_idx) = -dphi_f/dkx_f/lambda(f_idx);
        else
            GH_matrix_f(t_idx, f_idx) = 0;
        end
    end
end

%% GH shift_b 计算
lambda = c./freq; % Wavelength in meters
k0 = 2*pi./lambda; % Wave number in vacuum

GH_matrix_b = zeros(num_theta, num_freq);
for t_idx = 1:num_theta
    current_theta = theta(t_idx); % in degrees
    theta_rad = deg2rad(current_theta); % convert to radians
    
    for f_idx = 1:num_freq
        % Calculate kx component (parallel to interface)
        kx = k0(f_idx) * sin(theta_rad);
        
        % Calculate phase derivative numerically
        if f_idx == 1
            % Forward difference for first point
            dphi_b = phase_matrix_b(t_idx, f_idx+1) - phase_matrix_b(t_idx, f_idx);
            dkx_b = k0(f_idx+1)*sin(theta_rad) - kx;
        elseif f_idx == num_freq
            % Backward difference for last point
            dphi_b = phase_matrix_b(t_idx, f_idx) - phase_matrix_b(t_idx, f_idx-1);
            dkx_b = kx - k0(f_idx-1)*sin(theta_rad);
        else
            % Central difference for interior points
            dphi_b = phase_matrix_b(t_idx, f_idx+1) - phase_matrix_b(t_idx, f_idx-1);
            dkx_b = k0(f_idx+1)*sin(theta_rad) - k0(f_idx-1)*sin(theta_rad);
        end
        
        % Calculate GH shift according to formula (1)
        if dkx_b ~= 0
            GH_matrix_b(t_idx, f_idx) = -dphi_b/dkx_b/lambda(f_idx);
        else
            GH_matrix_b(t_idx, f_idx) = 0;
        end
    end
end
%% GH shift 二维图像
figure;
imagesc(freq/1e12, theta, GH_matrix_b);
set(gca, 'YDir', 'normal'); % 确保角度轴方向正确

xlim([22.1,22.3]);       
set(gca,'xtick',[22.1:0.05:22.3]);
xlabel('f (THz)');
ylim([0,50]);  
set(gca,'ytick',[0:10:50]); 
ylabel('Incident Angle (degrees)'); 

% 标记中心频率
line([f0 f0], ylim, 'Color', 'k', 'LineStyle', '--');
text(f0+0.5, mean(ylim), ['f_0 = ', num2str(f0, '%.1f'), ' THz'], 'Color', 'k');

%% GH shift backward三维图像
P1=ones(1,501)*5;
P2=ones(1,501)*10;
P3=ones(1,501)*15;

jxfigure(0.6,0.5)
surf(freq/1e12, theta, GH_matrix_b)
hold on
% plot3(freq/1e12,P1,GH_matrix(101,:)*10^-3);
% hold on
% plot3(freq/1e12,P2,GH_matrix(201,:)*10^-3);
% hold on
% plot3(freq/1e12,P3,GH_matrix(301,:)*10^-3);

alpha(0.6)
shading flat
view([90,0]);
jxcolormap('fireice',256)

jxlabel('f(THz)','\theta(degree)','\Delta/\lambda'); 
        
xlim([22.16,22.19]);       
set(gca,'xtick',[22.16:0.01:22.19]);
xlabel('f (THz)');
ylim([5,40]);  
set(gca,'ytick',[5:5:40]); 
ylabel('Incident Angle (degrees)'); 
zlim([-10000,20000]);                        
set(gca,'ztick',[-10000:5000:20000]); 

%% GH shift forward三维图像
P1=ones(1,501)*5;
P2=ones(1,501)*10;
P3=ones(1,501)*15;

jxfigure(0.6,0.5)
surf(freq/1e12, theta, GH_matrix_f)
hold on
% plot3(freq/1e12,P1,GH_matrix(101,:)*10^-3);
% hold on
% plot3(freq/1e12,P2,GH_matrix(201,:)*10^-3);
% hold on
% plot3(freq/1e12,P3,GH_matrix(301,:)*10^-3);

alpha(0.6)
shading flat
view([0,0]);
jxcolormap('fireice',256)

jxlabel('f(THz)','\theta(degree)','\Delta/\lambda'); 
        
xlim([22.16,22.19]);       
set(gca,'xtick',[22.16:0.03:22.19]);
xlabel('f (THz)');
ylim([5,40]);  
set(gca,'ytick',[5:5:40]); 
ylabel('Incident Angle (degrees)'); 
zlim([-15000,15000]);                        
set(gca,'ztick',[-15000:5000:15000]); 

%% GH shift back一维图像
jxfigure(0.2,0.2);
h1=jxplot(freq/1e12,GH_matrix_b(232,:),'r-','LineWidth',1);
hold on
h2=jxplot(freq/1e12,GH_matrix_b(233,:),'g-','LineWidth',1);
hold on
h3=jxplot(freq/1e12,GH_matrix_b(234,:),'b-','LineWidth',1);
hold on
% hleg1=jxlegend([h1,h2,h3],{'\theta=10 degree','\theta=15 degree','\theta=20 degree'},3);
% set(hleg1,'FontSize',8);
% xlim([20,40]);       
% set(gca,'xtick',[20:5:40]);
% xlim([21.5,23.5]);       
% set(gca,'xtick',[21.5:0.5:23.5]);
xlim([22.16,22.19]);       
set(gca,'xtick',[22.16:0.03:22.19]);
% xlim([21,34]);       
% set(gca,'xtick',[21:1:34]);
% ylim([-5000,1000]);  
% set(gca,'ytick',[-5000:1000:1000]); 
xlabel('f (THz)');
ylabel('GH');    

%% 绘制透射谱二维图像
jxfigure(0.6,0.6);
imagesc(freq/1e12, theta, log10(T_matrix_f));
% imagesc(freq/1e12, theta, T_matrix);
set(gca, 'YDir', 'normal'); % 确保角度轴方向正确

xlim([21,23.5]);       
set(gca,'xtick',[21:0.5:23.5]);
xlabel('f (THz)');
ylim([0,50]);  
set(gca,'ytick',[0:10:50]); 
ylabel('\theta');                      

% title('Transmission Spectrum for TM Polarization');
colorbar;
colormap('jet'); % 使用jet色图增强可视化效果
caxis([0 1]); % 设置颜色范围为0到1

% 添加中心频率标记
hold on;
line([c/lambda0/1e12 c/lambda0/1e12], [0 50], 'Color', 'w', 'LineStyle', '--', 'LineWidth', 1);
% text(c/lambda0/1e12+2, q_max-5, ['\lambda_0 = ', num2str(lambda0*1e6, '%.2f'), ' \mum'], 'Color', 'w', 'FontSize', 10);

% 优化图形显示
set(gca, 'FontSize', 12);
% grid on;

%% 绘制反射谱二维图像
jxfigure(0.7,0.6);
imagesc(freq/1e12, theta, T_matrix_b);
% imagesc(freq/1e12, theta, log10(R_matrix_f));
% imagesc(freq/1e12, theta, R_matrix);
set(gca, 'YDir', 'normal'); % 确保角度轴方向正确
xlim([21,24]);       
set(gca,'xtick',[21:1:24]);
% xlim([22.1,22.3]);       
% set(gca,'xtick',[22.1:0.1:22.3]);
xlabel('f (THz)');
ylim([0,50]);  
set(gca,'ytick',[0:10:50]); 
ylabel('\theta');                        

% title('Transmission Spectrum for TM Polarization');
colorbar;
colormap('jet'); % 使用jet色图增强可视化效果
caxis([0 1]); % 设置颜色范围为0到1
set(gca, 'FontSize', 12);
% 添加中心频率标记
hold on;
line([c/lambda0/1e12 c/lambda0/1e12], [0 50], 'Color', 'w', 'LineStyle', '--', 'LineWidth', 1);
% text(c/lambda0/1e12+2, q_max-5, ['\lambda_0 = ', num2str(lambda0*1e6, '%.2f'), ' \mum'], 'Color', 'w', 'FontSize', 10);
% 优化图形显示
text(5, 0.5, '数据标签', 'Color', [0 0 0], 'FontSize', 10); % 使用RGB值指定纯黑
% grid on;
%%
% jxprint('Weyl_PT_GH_b2_Ef150_g2_N6_q5_T_theta');
% jxprinteps('Weyl_PT_GH_b2_Ef150_g2_N6_q5_T_theta');
%% T_fre_theta_1to3
jxfigure(0.6,0.5);
h1=jxplot(freq/1e12,T_matrix_f(101,:),'r-','LineWidth',1);
hold on
h2=jxplot(freq/1e12,T_matrix_f(232,:),'g-.','LineWidth',1);
hold on
h3=jxplot(freq/1e12,T_matrix_f(233,:),'b:','LineWidth',1);
hold on
hleg1=jxlegend([h1,h2,h3],{'\theta=10 degree','\theta=13 degree','\theta=16 degree'},3);
% set(hleg1,'FontSize',8);
% xlim([21,36]);       
% set(gca,'xtick',[21:3:36]);
% xlim([28,33]);       
% set(gca,'xtick',[28:1:33]);
xlim([22.1,22.3]);       
set(gca,'xtick',[22.1:0.1:22.3]);
% xlim([34.75,35.3]);       
% set(gca,'xtick',[34.75:0.13:35.3]);
xlabel('f (THz)');
% ylim([0,2.5]);  
% set(gca,'ytick',[0:0.5:2.5]); 
ylabel('T');    

% % 添加中心频率标记
% hold on;
% line([c/lambda0/1e12 c/lambda0/1e12], [theta_min theta_max], 'Color', 'b', 'LineStyle', '--', 'LineWidth', 1);
% text(c/lambda0/1e12+2, theta_max-5, ['f0 = ', num2str(f0, '%.2f'), 'THz'], 'Color', 'b', 'FontSize', 10);

%% R_fre_theta_1to3
jxfigure(0.6,0.5);
h1=jxplot(freq/1e12,R_matrix_b(101,:),'r-','LineWidth',1);
hold on
h2=jxplot(freq/1e12,R_matrix_b(151,:),'g-.','LineWidth',1);
hold on
h3=jxplot(freq/1e12,R_matrix_b(201,:),'b:','LineWidth',1);
hold on
hleg1=jxlegend([h1,h2,h3],{'\theta=10 degree','\theta=13 degree','\theta=16 degree'},3);
% set(hleg1,'FontSize',8);
% xlim([21,36]);       
% set(gca,'xtick',[21:3:36]);
% xlim([24,35]);       
% set(gca,'xtick',[24:1:35]);
xlim([21.5,23.5]);       
set(gca,'xtick',[21.5:0.5:23.5]);
% xlim([21,23.5]);       
% set(gca,'xtick',[21:2.5:23.5]);
% xlim([34.75,35.3]);       
% set(gca,'xtick',[34.75:0.13:35.3]);
xlabel('f (THz)');
ylim([0,2]);  
set(gca,'ytick',[0:2:2]); 
ylabel('R_b');   

%% log Phi T,Rf,Rb
jxfigure(0.6,0.5);
h1=jxplot(freq/1e12,log10(phase_matrix_t(101,:)),'r-','LineWidth',1);
hold on
h2=jxplot(freq/1e12,log10(phase_matrix_f(101,:)),'g-.','LineWidth',1);
hold on
h3=jxplot(freq/1e12,log10(phase_matrix_b(101,:)),'b:','LineWidth',1);
hold on
hleg1=jxlegend([h1,h2,h3],{'\phi_t','\phi_{rf}','\phi_{rb}'},3);
% set(hleg1,'FontSize',8);
% xlim([21,36]);       
% set(gca,'xtick',[21:3:36]);
% xlim([24,35]);       
% set(gca,'xtick',[24:1:35]);
xlim([22.1,22.3]);       
set(gca,'xtick',[22.1:0.05:22.3]);
% xlim([21,23.5]);       
% set(gca,'xtick',[21:2.5:23.5]);
% xlim([34.75,35.3]);       
% set(gca,'xtick',[34.75:0.13:35.3]);
xlabel('f (THz)');
ylim([-1.2,0.6]);  
set(gca,'ytick',[-1.2:0.6:0.6]); 
ylabel('R_b');   
%% T,Rf,Rb
jxfigure(0.6,0.5);
h1=jxplot(freq/1e12,T_matrix_f(101,:),'r-','LineWidth',1);
hold on
h2=jxplot(freq/1e12,R_matrix_f(101,:),'g-.','LineWidth',1);
hold on
h3=jxplot(freq/1e12,R_matrix_b(101,:),'b:','LineWidth',1);
hold on
hleg1=jxlegend([h1,h2,h3],{'T','R_f','R_b'},3);
% set(hleg1,'FontSize',8);
% xlim([21,36]);       
% set(gca,'xtick',[21:3:36]);
% xlim([24,35]);       
% set(gca,'xtick',[24:1:35]);
xlim([22.1,22.3]);       
set(gca,'xtick',[22.1:0.05:22.3]);
% xlim([21,23.5]);       
% set(gca,'xtick',[21:2.5:23.5]);
% xlim([34.75,35.3]);       
% set(gca,'xtick',[34.75:0.13:35.3]);
xlabel('f (THz)');
% ylim([-1.2,0.6]);  
% set(gca,'ytick',[-1.2:0.6:0.6]); 
ylabel('R_b');   
%% T,Rf,Rb
jxfigure(0.6,0.5);
h1=jxplot(freq/1e12,T_matrix_f(101,:),'r-','LineWidth',1);
hold on
h2=jxplot(freq/1e12,R_matrix_f(101,:),'g-.','LineWidth',1);
hold on
h3=jxplot(freq/1e12,R_matrix_b(101,:),'b:','LineWidth',1);
hold on
hleg1=jxlegend([h1,h2,h3],{'T','R_f','R_b'},3);
% set(hleg1,'FontSize',8);
% xlim([21,36]);       
% set(gca,'xtick',[21:3:36]);
% xlim([24,35]);       
% set(gca,'xtick',[24:1:35]);
% xlim([22.1,22.3]);       
% set(gca,'xtick',[22.1:0.05:22.3]);
% xlim([21,23.5]);       
% set(gca,'xtick',[21:2.5:23.5]);
% xlim([34.75,35.3]);       
% set(gca,'xtick',[34.75:0.13:35.3]);
xlabel('f (THz)');
ylim([0,10]);  
set(gca,'ytick',[0:2:10]); 
ylabel('R_b');  

%% Rf phase一次修正
% 检测并消除反射系数相位跳变，主循环计算每个角度和频率点
for f_idx = 1:num_freq
    for t_idx = 1:num_theta
         % 处理相位跳变
        if f_idx > 200
            phase_diff_f(t_idx,f_idx) = phase_matrix_f(t_idx,f_idx) - phase_matrix_f(t_idx,f_idx-1);
            % 如果相位变化超过π，调整相位偏移
            if abs(phase_diff_f(t_idx,f_idx)) >pi
phase_matrix_f(t_idx,f_idx) = phase_matrix_f(t_idx,f_idx) - 2*pi;
            end
        end
    end
end
%% Rf phase二次修正
for f_idx = 1:num_freq
    for t_idx = 1:num_theta
         % 处理相位跳变
        if f_idx > 200
            phase_diff_f(t_idx,f_idx) = phase_matrix_f(t_idx,f_idx) - phase_matrix_f(t_idx,f_idx-1);
            
            % 如果相位变化超过π，调整相位偏移
            if abs(phase_diff_f(t_idx,f_idx)) >= 1.5*pi
phase_matrix_f(t_idx,f_idx) = phase_matrix_f(t_idx,f_idx) + 4*pi;
            end
        end
    end
end
%% Rf_phase_fre_theta_1to3
jxfigure(0.6,0.5);
h1=jxplot(freq/1e12,phase_matrix_f(101,:),'r-','LineWidth',1);
hold on
h2=jxplot(freq/1e12,phase_matrix_f(151,:),'g-','LineWidth',1);
hold on
h3=jxplot(freq/1e12,phase_matrix_f(201,:),'b-','LineWidth',1);
hold on
hleg1=jxlegend([h1,h2,h3],{'10','15','20'},3);
% set(hleg1,'FontSize',8);
% xlim([20,40]);       
% set(gca,'xtick',[20:5:40]);
% xlim([21,34]);       
% set(gca,'xtick',[21:1:34]);
xlim([21.5,23.5]);       
set(gca,'xtick',[21.5:0.5:23.5]);
% xlim([34.75,35.3]);       
% set(gca,'xtick',[34.75:0.13:35.3]);
xlabel('f (THz)');
% ylim([0,15]);  
% set(gca,'ytick',[0:5:15]); 
ylabel('\phi_rf');   

%% Rb phase一次修正
% 检测并消除反射系数相位跳变，主循环计算每个角度和频率点
for f_idx = 1:num_freq
    for t_idx = 1:num_theta
         % 处理相位跳变
        if f_idx > 1
            phase_diff_b(t_idx,f_idx) = phase_matrix_b(t_idx,f_idx) - phase_matrix_b(t_idx,f_idx-1);
            
            % 如果相位变化超过π，调整相位偏移
            if abs(phase_diff_b(t_idx,f_idx)) >= 1.5*pi
phase_matrix_b(t_idx,f_idx) = phase_matrix_b(t_idx,f_idx) + 2*pi;
            end
        end
    end
end
%% Rb phase二次修正
% 检测并消除反射系数相位跳变，主循环计算每个角度和频率点
for f_idx = 1:num_freq
    for t_idx = 1:num_theta
         % 处理相位跳变
        if f_idx > 1
            phase_diff_b(t_idx,f_idx) = phase_matrix_b(t_idx,f_idx) - phase_matrix_b(t_idx,f_idx-1);
            
            % 如果相位变化超过π，调整相位偏移
            if abs(phase_diff_b(t_idx,f_idx)) >= 1.5*pi
phase_matrix_b(t_idx,f_idx) = phase_matrix_b(t_idx,f_idx) - 2*pi;
            end
        end
    end
end
%% Rb_phase_fre_theta_1to3
jxfigure(0.6,0.5);
h1=jxplot(freq/1e12,phase_matrix_b(101,:),'r-','LineWidth',1);
hold on
h2=jxplot(freq/1e12,phase_matrix_b(151,:),'g-','LineWidth',1);
hold on
h3=jxplot(freq/1e12,phase_matrix_b(201,:),'b-','LineWidth',1);
hold on
hleg1=jxlegend([h1,h2,h3],{'10','15','20'},3);
% set(hleg1,'FontSize',8);
% xlim([20,40]);       
% set(gca,'xtick',[20:5:40]);
% xlim([21,34]);       
% set(gca,'xtick',[21:1:34]);
xlim([22,22.5]);       
set(gca,'xtick',[22:0.5:22.5]);
% xlim([34.75,35.3]);       
% set(gca,'xtick',[34.75:0.13:35.3]);
xlabel('f (THz)');
ylim([-2,10]);  
set(gca,'ytick',[-2:2:10]); 
ylabel('\phi_rf');  
%% Rb_phase_theta_fre_1to3
jxfigure(0.6,0.5);
h1=jxplot(theta,phase_matrix_b(:,2175),'r-','LineWidth',1);
hold on
h2=jxplot(theta,phase_matrix_b(:,2177),'g-','LineWidth',1);
hold on
h3=jxplot(theta,phase_matrix_b(:,2181),'b-','LineWidth',1);
hold on
% hleg1=jxlegend([h1,h2,h3],{'10','15','20'},3);
% set(hleg1,'FontSize',8);
% xlim([20,40]);       
% set(gca,'xtick',[20:5:40]);
% xlim([21,34]);       
% set(gca,'xtick',[21:1:34]);
% xlim([22,22.5]);       
% set(gca,'xtick',[22:0.5:22.5]);
xlim([10,30]);       
set(gca,'xtick',[10:5:30]);
xlabel('\theta');
% ylim([-2,10]);  
% set(gca,'ytick',[-2:2:10]); 
ylabel('\phi_rb');
%% Rb_phase_theta_fre_1to3
jxfigure(0.6,0.5);
h1=jxplot(theta,phase_matrix_b(:,2174),'r-','LineWidth',1);
hold on
h2=jxplot(theta,phase_matrix_b(:,2175),'g-','LineWidth',1);
hold on
h3=jxplot(theta,phase_matrix_b(:,2176),'b-','LineWidth',1);
hold on
h4=jxplot(theta,phase_matrix_b(:,2177),'c-','LineWidth',1);
hold on
h5=jxplot(theta,phase_matrix_b(:,2178),'m-','LineWidth',1);
hold on
h6=jxplot(theta,phase_matrix_b(:,2179),'y-','LineWidth',1);
hold on
% hleg1=jxlegend([h1,h2,h3],{'10','15','20'},3);
% set(hleg1,'FontSize',8);
% xlim([20,40]);       
% set(gca,'xtick',[20:5:40]);
% xlim([21,34]);       
% set(gca,'xtick',[21:1:34]);
% xlim([22,22.5]);       
% set(gca,'xtick',[22:0.5:22.5]);
xlim([10,30]);       
set(gca,'xtick',[10:5:30]);
xlabel('\theta');
% ylim([-2,10]);  
% set(gca,'ytick',[-2:2:10]); 
ylabel('\phi_rb');
%% T_phase_fre_theta_1to3
jxfigure(0.6,0.5);
h1=jxplot(freq/1e12,phase_matrix_f(101,:),'r-','LineWidth',1);
hold on
h2=jxplot(freq/1e12,phase_matrix_b(101,:),'g-.','LineWidth',1);
hold on
hleg1=jxlegend([h1,h2],{'\phi_{Tf}','\phi_{Tb}'},3);
% set(hleg1,'FontSize',8);
% xlim([20,40]);       
% set(gca,'xtick',[20:5:40]);
% xlim([21,34]);       
% set(gca,'xtick',[21:1:34]);
xlim([21,23.5]);       
set(gca,'xtick',[21:0.5:23.5]);
% xlim([34.75,35.3]);       
% set(gca,'xtick',[34.75:0.13:35.3]);
xlabel('f (THz)');
% ylim([0,15]);  
% set(gca,'ytick',[0:5:15]); 
ylabel('\phi_rf');   

%% 绘制电导率实部和虚部
jxfigure(0.6,0.5);
h1=plot(freq/1e12, sigma_real_array, 'b', 'LineWidth', 1.5);
hold on;
xlabel('f (THz)');
ylabel('\sigma_{real} (S/m)');
% title('Real Part of Conductivity');
xlim([f_min, f_max]/1e12);
% grid on;

jxfigure(0.6,0.5);
h1=plot(freq/1e12, sigma_imag_array, 'r', 'LineWidth', 1.5);
xlabel('f (THz)');
ylabel('\sigma_{imag} (S/m)');
% title('Imaginary Part of Conductivity');
xlim([f_min, f_max]/1e12);
% grid on;
% jxfigure(0.6,0.5);
% yyaxis left;
% plot(freq/1e12, sigma_real_array, 'b-', 'LineWidth', 1.5);
% ylabel('\sigma_{real} (S/m)');
% ylim([min(sigma_real_array) max(sigma_real_array)*1.1]);
% 
% yyaxis right;
% plot(freq/1e12, sigma_imag_array, 'r--', 'LineWidth', 1.5);
% ylabel('\sigma_{imag} (S/m)');
% ylim([min(sigma_imag_array) max(sigma_imag_array)*1.1]);
% 
% xlabel('f (THz)');
% title('WSM Conductivity');
% legend('\sigma_{real}', '\sigma_{imag}');
% xlim([f_min, f_max]/1e12);
%% 绘制介电常数曲线
figure;

% 绘制eps_eff的实部和虚部
subplot(2,1,1);
plot(freq/1e12, eps_eff_real, 'b-', 'LineWidth', 1.5);
hold on;
plot(freq/1e12, eps_eff_imag, 'r--', 'LineWidth', 1.5);
xlabel('f (THz)');
ylabel('\epsilon_{eff}');
title('Effective Dielectric Constant \epsilon_{eff}');
legend('Real part', 'Imaginary part');
xlim([f_min, f_max]/1e12);
grid on;

%% 绘制各介电常数分量
jxfigure(0.6,0.5);
h1=plot(freq/1e12, eps_d_real, 'b-', 'LineWidth', 1.5);
hold on;
h2=plot(freq/1e12, eps_d_imag, 'b--', 'LineWidth', 1.5);
hold on;
h3=plot(freq/1e12, real(eps_a_array), 'g-', 'LineWidth', 1.5);
hold on;
h4=plot(freq/1e12, imag(eps_a_array), 'g--', 'LineWidth', 1.5);
hold on;
hleg1=jxlegend([h1,h2,h3,h4],{'\epsilon_d real', '\epsilon_d imag', '\epsilon_a real', '\epsilon_a imag'},3);
xlabel('f (THz)');
ylabel('\epsilon components');
title('Dielectric Constant Components');
xlim([f_min, f_max]/1e12);

% grid on;

%% 绘制eps_eff的实部和虚部(单独大图)
jxfigure(0.6,0.5);
yyaxis left;
h1=jxplot(freq/1e12, eps_eff_real, 'b-', 'LineWidth', 1);
ylabel('Re(\epsilon_{eff})');
% ylim([min(eps_eff_real)*0.9 max(eps_eff_real)*1.1]);
hold on;
yyaxis right;
h2=jxplot(freq/1e12, eps_eff_imag, 'r--', 'LineWidth', 1);
ylabel('Im(\epsilon_{eff})');
% ylim([min(eps_eff_imag)*1.1 max(eps_eff_imag)*1.1]);
hold on;
xlabel('f (THz)');
% title('Weyl Semimetal Effective Dielectric Constant');
% legend('Real part', 'Imaginary part', 'Location', 'best');
hleg1=jxlegend([h1,h2],{'Real part','Imaginary part'},3);
xlim([f_min, f_max]/1e12);
grid on;

% 标记中心频率
hold on;
line([f0 f0], [min(eps_eff_imag) max(eps_eff_real)], 'Color', 'k', 'LineStyle', ':', 'LineWidth', 1);
text(f0+0.5, mean([min(eps_eff_imag), max(eps_eff_real)]), ...
    ['f_0 = ' num2str(f0, '%.2f') ' THz'], 'Color', 'k', 'FontSize', 10);
%% 绘制eps_eff的实部和虚部
jxfigure(0.6,0.5);
h1=jxplot(freq/1e12, eps_eff_real, 'b-', 'LineWidth', 1.5);
hold on;
h2=jxplot(freq/1e12, eps_eff_imag, 'r--', 'LineWidth', 1.5);
hold on;
hleg1=jxlegend([h1,h2],{'Real part','Imaginary part'},3);
xlim([20,40]);       
set(gca,'xtick',[20:5:40]);
% xlim([24,35]);       
% set(gca,'xtick',[24:1:35]);
% xlim([28,33]);       
% set(gca,'xtick',[28:1:33]);
% xlim([22.09,22.25]);       
% set(gca,'xtick',[22.09:0.07:22.25]);
% xlim([34.75,35.3]);       
% set(gca,'xtick',[34.75:0.13:35.3]);
xlabel('f (THz)');
ylabel('\epsilon_{eff}');
% title('Effective Dielectric Constant \epsilon_{eff}');
legend('Real part', 'Imaginary part');
grid on;