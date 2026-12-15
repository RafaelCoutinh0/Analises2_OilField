%% CONTROLE PI - VAZAO TOTAL POR DUAS BCS

raiz = configurar_projeto();

dados = load(fullfile(raiz,'outputs','modelo_linear.mat'));
lin = dados.lin;

% Matrizes do sistema
A = lin.A;
B = lin.B;

% Selecionar as frequências das BCS 1 e 2
B1 = B(:,2);
B2 = B(:,4);

% Selecionar q_tr (segundo estado)
Cq = lin.C(2,:);

% Obter as funções de transferência
G1 = tf(ss(A,B1,Cq,0));
G2 = tf(ss(A,B2,Cq,0));

% Minimizar cancelamentos polo-zero
G1 = minreal(G1,1e-5);
G2 = minreal(G2,1e-5);

fprintf('\nFT: f_BCS1 -> q_tr\n');
disp(G1)

fprintf('\nFT: f_BCS2 -> q_tr\n');
disp(G2)

% Numeradores e denominadores para Simulink
[num1,den1] = tfdata(G1,'v');
[num2,den2] = tfdata(G2,'v');

% Comparar respostas individuais
figure;
step(G1,G2);
legend('BCS 1','BCS 2');
grid on;


% G1 e G2: funções de transferência originais

[n1,d1] = tfdata(G1,'v');
[n2,d2] = tfdata(G2,'v');

% Ganhos estacionários
K1 = dcgain(G1);
K2 = dcgain(G2);

% Constantes de tempo equivalentes em baixa frequência
tau1 = d1(end-1)/d1(end) - n1(end-1)/n1(end);
tau2 = d2(end-1)/d2(end) - n2(end-1)/n2(end);

% Modelos de primeira ordem
G1_r = tf(K1,[tau1 1]);
G2_r = tf(K2,[tau2 1]);

disp('BCS 1 reduzida:')
G1_r

disp('BCS 2 reduzida:')
G2_r

% Comparação das respostas
figure;
step(G1,G1_r,400);
legend('Original','Reduzida');
grid on;

figure;
step(G2,G2_r,400);
legend('Original','Reduzida');
grid on;