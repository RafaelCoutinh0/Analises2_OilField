% G1 e G2: funções de transferência originais
% FT da BCS 1
num1 = [2.997 1.523 0.1377 0.003321];

den1 = [1 206.5 685.2 517.1 141.1 ...
    13.5 0.4912 0.005263];

% FT da BCS 2
num2 = [2.417 1.179 0.1055 0.002637];

den2 = [1 152.4 503.2 379.5 103.5 ...
    9.901 0.3603 0.00386];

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


% Planta equivalente
G_eq = G1_r + G2_r;

% Sintonia inicial
[Cpi,info] = pidtune(G_eq,'PI');

Kp = Cpi.Kp;
Ki = Cpi.Ki;

disp(Cpi)
disp(info)

% Malha fechada
T = feedback(Cpi*G_eq,1);

% Resposta para incremento de 5 m³/h na referência
figure;
step(5*T,400);
grid on;
ylabel('\Delta q_{tr} / (m^3/h)');
xlabel('Tempo / s');

fprintf('Malha fechada estável: %d\n',isstable(T));