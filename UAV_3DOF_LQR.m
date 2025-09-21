clear;
clc;
close all;

% === Constantes ===
g = 9.81;           % Gravidade [m/s²]
m = 2.1;            % Massa [kg]
rho = 1.225;        % Densidade do ar [kg/m³]
b = 1.55;            % Envergadura [m]
c_nominal = 0.25;   % Corda média [m]

% === Estado de equilíbrio ===
V0 = 10;           % velocidade de cruzeiro
gamma0 = 0;
psi0 = 0;
phi0 = 0;
alpha0 = 0;        % ângulo de ataque em cruzeiro (linearização)
x0 = 100;
y0 = 100;
h0 = 100;

% Vetor de condições iniciais dos estados
X0 = [10;
      0;
      0;
      100;
      100;
      100];

% === Cálculo aerodinâmico no ponto de equilíbrio ===
S = b * c_nominal;
AR = b / c_nominal;
e = 1.78 * (1 - 0.045 * AR^0.68) - 0.64;

CL0 = 0.2360;
CL_alpha = 0.106115;     % sensibilidade da sustentação ao alfa
CD0 = 0.00630;

CL_eq = CL0 + CL_alpha * alpha0;
CD_eq = CD0 + CL_eq^2 / (pi * e * AR);

L = 0.5 * rho * V0^2 * S * CL_eq;
D = 0.5 * rho * V0^2 * S * CD_eq;

% === Linearização: derivadas parciais ===
% Estados: x = [V; psi; gamma; x; y; h]
% psi -> guinada (yaw)
% gamma -> arfagem (pitch)
% Entradas: u = [phi; alpha]

% Matrizes A e B:
A = zeros(6);
B = zeros(6, 2);

% ∂V̇/∂V ≈ -1/m * ∂D/∂V
dD_dV = rho * V0 * S * CD_eq;
A(1,1) = -dD_dV / m;

% ∂ψ̇/∂V ≈ -1/(mV^2) * (L*sin(phi)) → desprezando sin(phi) ~ phi
A(2,1) = -L * phi0 / (m * V0^2);

% ∂γ̇/∂V ≈ -1/(mV^2) * (L*cos(phi) - mg)
A(3,1) = -(L - m*g) / (m * V0^2);

% ∂ẋ/∂V = cos(gamma)*sin(psi) ≈ 0
% ∂ẋ/∂gamma ≈ V0 * sin(psi) ≈ 0
% ∂ẋ/∂psi ≈ V0 * cos(gamma) * cos(psi) ≈ V0
A(4,2) = V0;

% ∂ẏ/∂psi ≈ -V0 * sin(psi) ≈ 0
A(5,3) = -V0 * sin(psi0);  % ~0
A(5,2) = -V0 * sin(psi0);  % ~0
A(5,1) = cos(gamma0) * cos(psi0);  % 1

% ∂ḣ/∂gamma = V0 * cos(gamma) ≈ V0
A(6,3) = V0;

% Derivadas em relação às entradas (u = [phi; alpha])
% ∂ψ̇/∂phi = (1/mV) * L * cos(phi) ≈ L / (mV)
B(2,1) = L / (m * V0);

% ∂γ̇/∂alpha via CL ≈ dL/dCL * dCL/dalpha = ...
dCL_dalpha = CL_alpha;
dL_dalpha = 0.5 * rho * V0^2 * S * dCL_dalpha;
B(3,2) = dL_dalpha / (m * V0);

% === Matrizes C e D (saídas = estados) ===
C = eye(6);
D = zeros(6, 2);

% === Exibir resultados ===
disp('Matriz A:'); 
disp(A);
disp('Matriz B:'); 
disp(B);
disp('Matriz C:'); 
disp(C);
disp('Matriz D:'); 
disp(D);

Co = ctrb(A, B);
rank_Co = rank(Co);

fprintf('Posto da matriz de controlabilidade: %d\n', rank_Co);

if rank_Co == size(A, 1)
disp('O sistema é controlável.');
else
disp('O sistema NÃO é controlável.');
end

% Abar = T⁻¹*A*T, Bbar = T⁻¹*B, Cbar = C*T

[Abar, Bbar, Cbar, T, k] = ctrbf(A, B, C);

disp(Abar);
disp(Bbar);
disp(Cbar);
disp(T);
%disp(k);

Ac = [Abar(3,3), Abar(3,4), Abar(3,5), Abar(3,6);
      Abar(4,3), Abar(4,4), Abar(4,5), Abar(4,6);
      Abar(5,3), Abar(5,4), Abar(5,5), Abar(5,6);
      Abar(6,3), Abar(6,4), Abar(6,5), Abar(6,6)];
  
Bc = [Bbar(3,1), Bbar(3,2);
      Bbar(4,1), Bbar(4,2);
      Bbar(5,1), Bbar(5,2);
      Bbar(6,1), Bbar(6,2)];
  
Cc = [Cbar(3,3), Cbar(3,4), Cbar(3,5), Cbar(3,6);
      Cbar(4,3), Cbar(4,4), Cbar(4,5), Cbar(4,6);
      Cbar(5,3), Cbar(5,4), Cbar(5,5), Cbar(5,6);
      Cbar(6,3), Cbar(6,4), Cbar(6,5), Cbar(6,6)];
  
Dc = zeros(4,2);

X0bar = T' * X0;

X0c = [X0bar(3,1);
       X0bar(4,1);
       X0bar(5,1);
       X0bar(6,1)];
  
n = size(Ac,1);

if rank(ctrb(Ac,Bc)) == n
    disp('Gp Controlável');
else
    disp('Gp Não controlável');
end

rank_Ob = rank(obsv(Ac,Cc));
if rank_Ob == size(Ac,1)
    disp('O sistema é observável.');
else
    disp('O sistema não é observável.');
end

Gc = ss(Ac, Bc, Cc, 0);

Gc_FT= tf(Gc);

%% Retornando o sistema não controlável
% 1. Reconstruir Ac, Bc, Cc
% Abar = T * A * T'
% Bbar = T * B
% Cbar = C T'
% A = T' * Abar * T


% 2. Aplicar a transformação inversa para obter as matrizes originais
A_revertido = T' * Abar * T;
B_revertido = T' * Bbar;
C_revertido = T * Cbar;
X0_revertido = T * X0bar;

% Exibir os resultados
disp("Matriz A revertida:");
disp(A_revertido);
disp("Matriz A original:");
disp(A);
disp("Matriz B revertida:");
disp(B_revertido);
disp("Matriz B original:");
disp(B);
disp("Matriz C revertida:");
disp(C_revertido);
disp("Matriz C original:");
disp(C);
disp("Matriz X0 revertida:");
disp(X0_revertido);
disp("Matriz X0 original:");
disp(X0);

Q = eye(4);
%Q(3,3) = 100;
R = eye(2);

[K,S,CLP] = lqr(Ac,Bc,Q,R);

sys1 = ss(Ac-Bc*K,0*Bc,Cc,Dc);

% Parâmetros da simulação
t = 0:0.01:10;  % Vetor de tempo de 0 a 10s com passo de 0.01s
freq = 1;       % Frequência em Hz
amp_u1 = 0.5;  % Amplitude para phi (rad)
amp_u2 = 0.5; % Amplitude para alpha (rad)
fase_u1 = 0;   % Fase para phi (rad)
fase_u2 = pi; % Fase para alpha (rad) - defasagem de 90 graus

% Criar as entradas senoidais
%u1 = amp_u1 * sin(2*pi*freq*t + fase_u1);
%u2 = amp_u2 * sin(2*pi*freq*t + fase_u2);

% Entradas sinais unitários
u1 = 1*ones(size(t));
u2 = 1*ones(size(t));

% Combinar as entradas em uma matriz (2 linhas para as 2 entradas)
u = [u1; u2];

% Plot do sinal de entrada
figure(1);
plot(t, u1, 'b', t, u2, 'r');
ylim([-2,2]);
title('Sinais de Entradas Senoidais Defasadas');
legend('Entrada 1', 'Entrada 2');
xlabel('Tempo (s)');
ylabel('Amplitude (rad)');
grid on;

% Simular a resposta
[y1, t_out, x1] = lsim(sys1, u, t, X0c);

% Plot dos resultados
figure(2);
subplot(4,1,1);
plot(t_out, x1(:,1));
title('Resposta do Estado 1');
xlabel('Tempo (s)');
ylabel('Amplitude');
grid on;

subplot(4,1,2);
plot(t_out, x1(:,2));
title('Resposta do Estado 2');
xlabel('Tempo (s)');
ylabel('Amplitude');
grid on;

subplot(4,1,3);
plot(t_out, x1(:,3));
title('Resposta do Estado 3');
xlabel('Tempo (s)');
ylabel('Amplitude');
grid on;

subplot(4,1,4);
plot(t_out, x1(:,4));
title('Resposta do Estado 4');
xlabel('Tempo (s)');
ylabel('Amplitude');
grid on;

Kaumentado = [0, 0, K(1,1), K(1,2), K(1,3), K(1,4);
              0, 0, K(2,1), K(2,2), K(2,3), K(2,4)];
     
%sys2 = ss(A-B*Kaumentado,0*B,C,D);
sys2 = ss(Abar-Bbar*Kaumentado,0*Bbar,Cbar,D);

% Simular a resposta
[y2, t_out, x2] = lsim(sys2, u, t, X0);

figure(3);
subplot(3,1,1);
plot(t_out, x2(:,1));
title('Resposta do Estado 1');
xlabel('Tempo (s)');
ylabel('Amplitude');
grid on;

subplot(3,1,2);
plot(t_out, x2(:,2));
title('Resposta do Estado 2');
xlabel('Tempo (s)');
ylabel('Amplitude');
grid on;

subplot(3,1,3);
plot(t_out, x2(:,3));
title('Resposta do Estado 3');
xlabel('Tempo (s)');
ylabel('Amplitude');
grid on;

figure(4);
subplot(3,1,1);
plot(t_out, x2(:,4));
title('Resposta do Estado 4');
xlabel('Tempo (s)');
ylabel('Amplitude');
grid on;

subplot(3,1,2);
plot(t_out, x2(:,5));
title('Resposta do Estado 5');
xlabel('Tempo (s)');
ylabel('Amplitude');
grid on;

subplot(3,1,3);
plot(t_out, x2(:,6));
title('Resposta do Estado 6');
xlabel('Tempo (s)');
ylabel('Amplitude');
grid on;

% Plot do sistema reveritdo com sentido físico
K_revertido = Kaumentado * T;

sys3 = ss(A_revertido-B_revertido*K_revertido,0*B_revertido,C_revertido,D);

% Simular a resposta
[y3, t_out, x3] = lsim(sys3, u, t, X0);

figure(5);
subplot(3,1,1);
plot(t_out, x3(:,1));
title('Resposta do Estado 1: Velocidade (V)');
xlabel('Tempo (s)');
ylabel('Amplitude');
grid on;

subplot(3,1,2);
plot(t_out, x3(:,2));
title('Resposta do Estado 2: Guinada (Psi)');
xlabel('Tempo (s)');
ylabel('Amplitude');
grid on;

subplot(3,1,3);
plot(t_out, x3(:,3));
title('Resposta do Estado 3: Arfagem (Gamma)');
xlabel('Tempo (s)');
ylabel('Amplitude');
grid on;

figure(6);
subplot(3,1,1);
plot(t_out, x3(:,4));
title('Resposta do Estado 4: x');
xlabel('Tempo (s)');
ylabel('Amplitude');
grid on;

subplot(3,1,2);
plot(t_out, x3(:,5));
title('Resposta do Estado 5: y');
xlabel('Tempo (s)');
ylabel('Amplitude');
grid on;

subplot(3,1,3);
plot(t_out, x3(:,6));
title('Resposta do Estado 6: h');
xlabel('Tempo (s)');
ylabel('Amplitude');
grid on;

% Plot 2D trajetória x e y
figure(7);
plot(x3(:,4), x3(:,5));
xlabel('x (m)'); 
ylabel('y (m)'); 
title('Trajetória 2D X x Y');
grid on;

% Plot 3D trajetória x, y e h
figure(8);
plot3(x3(:,4), x3(:,5), x3(:,6));
xlabel('x (m)'); 
ylabel('y (m)'); 
zlabel('h (m)');
title('Trajetória 3D');
grid on;

figure(9);
plot(t, y3(:,6));
xlabel('Tempo (s)');
ylabel('h (m)'); 
title('Altura em função do tempo');
grid on;

sys_revertido = ss(A_revertido, B_revertido, C_revertido, D);

% Simular a resposta
[y4, t_out, x4] = lsim(sys_revertido, u, t, X0);

% Plot Altura em função do tempo MF
figure(10);
plot(t_out, y4(:,6));
xlabel('Tempo (s)');
ylabel('h (m)'); 
title('Altura em função do tempo Sistema Revertido');
grid on;

%% Controle LQR aumentado para seguimento de referência em h
% Ganho LQR já calculado
K = K_revertido;

% Definições de equilíbrio
%X0_eq = X0;   % estado de equilíbrio (altura = 100 m)

X0_eq = [20;
         0;
         0;
         200;
         200;
         200];
     
u_lin = [1, 1];            % entrada de equilíbrio

% Dinâmica em malha fechada
Acl = A_revertido - B_revertido*K;
Bcl = B_revertido *(u_lin + K*X0_eq);

%u_lin = ones(1001,2)*(u_lin + K*X0_eq)';

sys_cl = ss(Acl, Bcl, C_revertido, D);

% Sinal de entrada (constante em u_lin)
[y_cl, t_out, x_cl] = lsim(sys_cl, u, t, X0);

% Plot Altura em função do tempo MF
figure(11);
subplot(3,1,1);
plot(t_out, x_cl(:,4),'b','LineWidth',1.5); 
hold on;
yline(X0_eq(4,1),'g--','LineWidth',2);
title('Estado 4: X');
xlabel('Tempo (s)');
ylabel('x (m)');
legend('x(t)','x_{ref}');
ylim([0,250]);
grid on;

subplot(3,1,2)
plot(t_out, x_cl(:,5),'b','LineWidth',1.5); 
hold on;
yline(X0_eq(5,1),'g--','LineWidth',2);
title('Estado 5: Y');
xlabel('Tempo (s)');
ylabel('y (m)');
legend('y(t)','y_{ref}');
ylim([0,250]);
grid on;

subplot(3,1,3)
plot(t_out, x_cl(:,6),'b','LineWidth',1.5); 
hold on;
yline(X0_eq(6,1),'g--','LineWidth',2);
title('Estado 6: H');
xlabel('Tempo (s)'); 
ylabel('h (m)');
legend('h(t)','h_{ref}');
ylim([0,250]);
grid on;

sgtitle('Resposta em malha fechada (LQR com ponto de equilíbrio)');

% Plot Trajetória 3D em MF
figure(12);
plot3(x_cl(:,4), x_cl(:,5), x_cl(:,6),'LineWidth',3);
xlabel('x (m)'); 
ylabel('y (m)'); 
zlabel('h (m)');
title('Trajetória 3D em Malha Fechada');
xlim([0, 300]);
ylim([0, 300]);
zlim([0, 300]);
grid on;


X0_eq_transf = ones(1001,1) * X0_eq';

erro = x_cl - X0_eq_transf;

erro_transp = erro'; %(6,1001)

u = -K*erro_transp;

figure(13);
plot(t, u)
title('Gráfico da ação de controle');
xlabel('Tempo (s)');
ylabel('Ação de controle dU');
grid on;

figure(14);
plot(t, erro);
title('Gráfico do erro');
xlabel('Tempo (s)');
ylabel('Erro');
legend('show');
grid on;


