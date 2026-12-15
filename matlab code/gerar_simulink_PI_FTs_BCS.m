%% CONTROLE PI DE q_tr POR DUAS FTs REDUZIDAS (SEM BLOCO STATE-SPACE)
% Projeto: dois pocos com BCS - modelo linearizado em desvios.
% Requer: Simulink, Control System Toolbox, configurar_projeto.m,
%         sym_dynamics.m e outputs/modelo_linear.mat.
% Se outputs/comparacao_FT_NL_qtr.mat existir, usa as FTs validadas Gr.
% Caso contrario, usa as aproximacoes de primeira ordem abaixo.
% O script gera controle_PI_FTs_BCS.slx, mas nao executa a simulacao.

raiz = configurar_projeto();
S = load(fullfile(raiz,'outputs','modelo_linear.mat'),'lin');
lin = S.lin;
mdl = sym_dynamics();

% Valores absolutos no ponto de operacao
q_tr_ss = lin.x_ss(2);                            % m^3/h
idx_f = lin.nomes.idx_u([2 4]);                   % indices nas entradas do DAE
f_nom = mdl.u0(idx_f);
f1_ss = f_nom(1);                                 % Hz
f2_ss = f_nom(2);                                 % Hz

% FTs validadas no script comparar_FT_NL_qtr.m
arquivo_validacao = fullfile(raiz,'outputs','comparacao_FT_NL_qtr.mat');
if isfile(arquivo_validacao)
    V = load(arquivo_validacao,'Gr');
    G1_r = V.Gr{1};
    G2_r = V.Gr{2};
    fprintf('Utilizando as FTs de 1a ordem salvas pela comparacao NL.\n');
else
    % APROXIMACOES COM COEFICIENTES ARREDONDADOS, usadas se nao houver .mat
    G1_r = tf(0.6310,[51.87 1]);
    G2_r = tf(0.6832,[53.33 1]);
    warning('Arquivo de validacao nao encontrado; usando aproximacoes arredondadas.');
end

[num1,den1] = tfdata(G1_r,'v');
[num2,den2] = tfdata(G2_r,'v');

% A MESMA variacao v(t) e aplicada a ambas as frequencias:
% Delta f_BCS1 = v, Delta f_BCS2 = v
G_eq = minreal(G1_r + G2_r);
Cpi = pidtune(G_eq,'PI');
Kp = Cpi.Kp;
Ki = Cpi.Ki;

% Saturacao do PI em DESVIOS de frequencia, respeitando as duas BCS.
f_min = 35;
f_max = 65;
du_min = max(f_min - f_nom(:));
du_max = min(f_max - f_nom(:));
if ~(du_min < du_max)
    error('Sem faixa viavel para variacao comum das frequencias.');
end

fprintf('\nqtr_ss = %.6f m3/h\n',q_tr_ss);
fprintf('f1_ss = %.4f Hz; f2_ss = %.4f Hz\n',f1_ss,f2_ss);
fprintf('Kp = %.8g; Ki = %.8g\n',Kp,Ki);
fprintf('Limites da variacao comum: [%.4f, %.4f] Hz\n',du_min,du_max);
fprintf('Funcoes de transferencia usadas:\n');
disp(G1_r); disp(G2_r);

% Criar modelo Simulink
modelo = 'controle_PI_FTs_BCS';
if bdIsLoaded(modelo)
    close_system(modelo,0);
end
new_system(modelo);
open_system(modelo);

add_block('simulink/Sources/Step',[modelo '/Referencia_qtr'], ...
    'Time','20','Before','q_tr_ss','After','q_tr_ss + 5', ...
    'Position',[30 90 95 120]);

add_block('simulink/Math Operations/Sum',[modelo '/Erro_qtr'], ...
    'Inputs','+-','Position',[145 87 175 125]);

add_block('simulink/Continuous/PID Controller',[modelo '/PI_qtr'], ...
    'Controller','PI','Form','Parallel','P','Kp','I','Ki', ...
    'LimitOutput','on','UpperSaturationLimit','du_max', ...
    'LowerSaturationLimit','du_min','AntiWindupMode','clamping', ...
    'Position',[220 82 305 132]);

add_block('simulink/Continuous/Transfer Fcn',[modelo '/FT_BCS1'], ...
    'Numerator','num1','Denominator','den1', ...
    'Position',[385 20 520 70]);

add_block('simulink/Continuous/Transfer Fcn',[modelo '/FT_BCS2'], ...
    'Numerator','num2','Denominator','den2', ...
    'Position',[385 140 520 190]);

add_block('simulink/Math Operations/Sum',[modelo '/Somar_delta_qtr'], ...
    'Inputs','++','Position',[575 92 605 123]);

% q_tr absoluto = q_tr_ss + Delta q_tr
add_block('simulink/Math Operations/Bias',[modelo '/qtr_absoluto'], ...
    'Bias','q_tr_ss','Position',[650 94 745 120]);

% Frequencias absolutas monitoradas (as FTs recebem apenas os desvios)
add_block('simulink/Math Operations/Bias',[modelo '/f1_absoluta'], ...
    'Bias','f1_ss','Position',[385 235 475 265]);
add_block('simulink/Math Operations/Bias',[modelo '/f2_absoluta'], ...
    'Bias','f2_ss','Position',[385 290 475 320]);

add_block('simulink/Signal Routing/Mux',[modelo '/Mux_qtr'], ...
    'Inputs','2','Position',[795 42 800 112]);
add_block('simulink/Sinks/Scope',[modelo '/Scope_qtr'], ...
    'Position',[850 64 913 97]);

add_block('simulink/Signal Routing/Mux',[modelo '/Mux_freq'], ...
    'Inputs','2','Position',[540 245 545 315]);
add_block('simulink/Sinks/Scope',[modelo '/Scope_freq'], ...
    'Position',[610 265 673 299]);

% Malha fechada da vazao
add_line(modelo,'Referencia_qtr/1','Erro_qtr/1','autorouting','on');
add_line(modelo,'Erro_qtr/1','PI_qtr/1','autorouting','on');
add_line(modelo,'PI_qtr/1','FT_BCS1/1','autorouting','on');
add_line(modelo,'PI_qtr/1','FT_BCS2/1','autorouting','on');
add_line(modelo,'FT_BCS1/1','Somar_delta_qtr/1','autorouting','on');
add_line(modelo,'FT_BCS2/1','Somar_delta_qtr/2','autorouting','on');
add_line(modelo,'Somar_delta_qtr/1','qtr_absoluto/1','autorouting','on');
add_line(modelo,'qtr_absoluto/1','Erro_qtr/2','autorouting','on');

% Visualizacao de referencia e vazao
add_line(modelo,'Referencia_qtr/1','Mux_qtr/1','autorouting','on');
add_line(modelo,'qtr_absoluto/1','Mux_qtr/2','autorouting','on');
add_line(modelo,'Mux_qtr/1','Scope_qtr/1','autorouting','on');

% Visualizacao das frequencias absolutas
add_line(modelo,'PI_qtr/1','f1_absoluta/1','autorouting','on');
add_line(modelo,'PI_qtr/1','f2_absoluta/1','autorouting','on');
add_line(modelo,'f1_absoluta/1','Mux_freq/1','autorouting','on');
add_line(modelo,'f2_absoluta/1','Mux_freq/2','autorouting','on');
add_line(modelo,'Mux_freq/1','Scope_freq/1','autorouting','on');

set_param(modelo,'StopTime','500','Solver','ode45');
save_system(modelo,fullfile(raiz,[modelo '.slx']));
open_system(modelo);
fprintf('\nModelo criado: %s\n',fullfile(raiz,[modelo '.slx']));
fprintf('Referencia: qtr_ss -> qtr_ss + 5 m3/h em 20 s.\n');
fprintf('Execute a simulacao pelo botao Run do Simulink.\n');
