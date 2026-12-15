function adicionar_NL_ao_Simulink(modo_realimentacao)
% ADICIONAR_NL_AO_SIMULINK: adiciona planta DAE ao modelo PI + FTs existente.
%
% Uso:
%   adicionar_NL_ao_Simulink('NL') % RECOMENDADO: PI realimentado pela NL
%   adicionar_NL_ao_Simulink('FT') % PI realimentado pela FT (teste em paralelo)
%
% O programa NAO sobrescreve o projeto original. Cria:
%   controle_PI_FTs_e_NL.slx
% Abre Scope_qtr com 3 sinais: referencia, FT, NL.
%
% Requisitos: gerar_simulink_PI_FTs_BCS.m executado ao menos uma vez
% (para criar controle_PI_FTs_BCS.slx), sym_dynamics.m e CasADi no path.

if nargin < 1, modo_realimentacao = 'NL'; end
modo_realimentacao = upper(char(modo_realimentacao));
assert(any(strcmp(modo_realimentacao,{'FT','NL'})), ...
    'Escolha ''NL'' ou ''FT'' para a malha de realimentacao.');

raiz = configurar_projeto();
base = 'controle_PI_FTs_BCS';
novo = 'controle_PI_FTs_e_NL';
arq_base = fullfile(raiz,[base '.slx']);
arq_novo = fullfile(raiz,[novo '.slx']);
if ~isfile(arq_base)
    error('Modelo nao encontrado: %s. Execute gerar_simulink_PI_FTs_BCS primeiro.',arq_base);
end

% Preparacao das variaveis do modelo (sem substituir ganhos ajustados pelo usuario).
S = load(fullfile(raiz,'outputs','modelo_linear.mat'),'lin');
lin = S.lin;
q_tr_ss = double(lin.x_ss(2));
if isfield(lin,'u_ss') && numel(lin.u_ss)>=4
    f1_ss = double(lin.u_ss(2));
    f2_ss = double(lin.u_ss(4));
else
    % No DAE completo u0 = [f_BP; p_topside; f1; alpha1; f2; alpha2].
    f1_ss = 50;
    f2_ss = 50;
    warning('Usando 50 Hz para as duas BCS; verifique o ponto de operacao.');
end

% As variaveis exigidas pelas FTs devem existir no base workspace.
variaveis = {'num1','den1','num2','den2','Kp','Ki','du_min','du_max'};
faltam = variaveis(~cellfun(@(s) evalin('base',sprintf('exist(''%s'',''var'') == 1',s)),variaveis));
if ~isempty(faltam)
    % Reconstroi apenas variaveis ausentes, sem alterar os valores ja existentes.
    arquivo = fullfile(raiz,'outputs','comparacao_FT_NL_qtr.mat');
    if isfile(arquivo)
        V = load(arquivo,'Gr');
        G1 = V.Gr{1}; G2 = V.Gr{2};
    else
        G1 = tf(0.6310,[51.87 1]);
        G2 = tf(0.6832,[53.33 1]);
    end
    [n1,d1] = tfdata(G1,'v');
    [n2,d2] = tfdata(G2,'v');
    P = pidtune(G1+G2,'PI');
    defaults = struct('num1',n1,'den1',d1,'num2',n2,'den2',d2, ...
        'Kp',P.Kp,'Ki',P.Ki, ...
        'du_min',max([35-f1_ss,35-f2_ss]), ...
        'du_max',min([65-f1_ss,65-f2_ss]));
    for k = 1:numel(faltam)
        nome = faltam{k};
        assignin('base',nome,defaults.(nome));
    end
end
assignin('base','q_tr_ss',q_tr_ss);
assignin('base','f1_ss',f1_ss);
assignin('base','f2_ss',f2_ss);

% Criar copia do modelo anterior para evitar perda do original.
if bdIsLoaded(novo), close_system(novo,0); end
load_system(arq_base);
save_system(base,arq_novo);
if bdIsLoaded(novo), close_system(novo,0); end
load_system(arq_novo);
set_param(novo,'SimulationMode','normal');

% Vetor das frequencias ABSOLUTAS alimenta a planta DAE.
add_block('simulink/Signal Routing/Mux',[novo '/Mux_f_NL'], ...
    'Inputs','2','Position',[560 375 566 436]);
add_block('simulink/User-Defined Functions/Level-2 MATLAB S-Function', ...
    [novo '/Planta_NL'], ...
    'FunctionName','sfun_BCS_NL', ...
    'Position',[640 388 795 425]);
add_line(novo,'f1_absoluta/1','Mux_f_NL/1','autorouting','on');
add_line(novo,'f2_absoluta/1','Mux_f_NL/2','autorouting','on');
add_line(novo,'Mux_f_NL/1','Planta_NL/1','autorouting','on');

% Scope_qtr recebe 3 curvas na ordem:
% (1) referencia q_tr, (2) q_tr FT, (3) q_tr NL.
set_param([novo '/Mux_qtr'],'Inputs','3');
add_line(novo,'Planta_NL/1','Mux_qtr/3','autorouting','on');

% Selecionar qual planta fecha a malha do PI.
if strcmp(modo_realimentacao,'NL')
    delete_line(novo,'qtr_absoluto/1','Erro_qtr/2');
    add_line(novo,'Planta_NL/1','Erro_qtr/2','autorouting','on');
end

% Registro para grafico e avaliacao do erro no MATLAB, se desejado.
criar_log(novo,'Log_referencia','Referencia_qtr/1','qtr_ref_log',[800 145 895 172]);
criar_log(novo,'Log_FT','qtr_absoluto/1','qtr_ft_log',[800 185 895 212]);
criar_log(novo,'Log_NL','Planta_NL/1','qtr_nl_log',[800 340 895 367]);

set_param(novo,'StopTime','500','Solver','ode15s', ...
    'RelTol','1e-5','AbsTol','1e-7','MaxStep','1');
save_system(novo,arq_novo);
open_system(novo);
open_system([novo '/Scope_qtr']);

fprintf('\nModelo salvo em: %s\n',arq_novo);
fprintf('Realimentacao do PI: %s\n',modo_realimentacao);
fprintf('Scope_qtr: 1) Referencia; 2) FT reduzida; 3) NL (DAE).\n');
fprintf('Execute Run ou: out = sim(''%s'');\n',novo);
end

function criar_log(modelo,nome,origem,variavel,posicao)
add_block('simulink/Sinks/To Workspace',[modelo '/' nome], ...
    'VariableName',variavel,'SaveFormat','Timeseries', ...
    'Position',posicao);
add_line(modelo,origem,[nome '/1'],'autorouting','on');
end
