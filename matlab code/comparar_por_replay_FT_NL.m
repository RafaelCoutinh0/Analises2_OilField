function comparar_por_replay_FT_NL()
% COMPARAR_POR_REPLAY_FT_NL
% Alternativa SIMPLES: reutiliza simular_dae(mdl,t,U) SEM implementacao DAE
% no Simulink. Executa primeiro o PI+FT, registra os comandos absolutos f1/f2,
% aplica-os ao NL e importa a curva calculada no MESMO Scope do Simulink.
% Comparacao: mesma sequencia de comandos, MAS o PI continua realimentado pela FT.
%
% Uso: comparar_por_replay_FT_NL
% Requisitos: modelo controle_PI_FTs_BCS.slx e variaveis do PI no workspace
% (execute gerar_simulink_PI_FTs_BCS antes); simular_dae.m; sym_dynamics.m.

raiz = configurar_projeto();
base = 'controle_PI_FTs_BCS';
novo = 'controle_PI_replay_NL';
arq = fullfile(raiz,[novo '.slx']);
origem = fullfile(raiz,[base '.slx']);
if ~isfile(origem), error('Execute gerar_simulink_PI_FTs_BCS primeiro.'); end

if bdIsLoaded(novo), close_system(novo,0); end
load_system(origem);
save_system(base,arq);
if bdIsLoaded(novo), close_system(novo,0); end
load_system(arq);

% Captura os comandos reais, isto e, depois do PI e dos blocos Bias.
nomes = {'f1_absoluta/1','f2_absoluta/1','qtr_absoluto/1','Referencia_qtr/1'};
vars = {'f1_replay','f2_replay','qft_replay','qref_replay'};
for k = 1:4
    bloco = ['Captura_' num2str(k)];
    add_block('simulink/Sinks/To Workspace',[novo '/' bloco], ...
        'VariableName',vars{k},'SaveFormat','Timeseries', ...
        'Position',[770 220+40*k 885 245+40*k]);
    add_line(novo,nomes{k},[bloco '/1'],'autorouting','on');
end

fprintf('Simulando o controlador PI aplicado as FTs...\n');
res = sim(novo,'StopTime','500');
f1_ts = res.get('f1_replay');
f2_ts = res.get('f2_replay');
qft_ts = res.get('qft_replay');
qref_ts = res.get('qref_replay');

% Reconstroi os comandos em uma grade conhecida para o DAE original.
% A interpolacao linear e uma aproximacao das trajetorias continuas do PI.
t = 0:1:500;
f1 = interp1(f1_ts.Time(:),squeeze(f1_ts.Data),t,'linear','extrap');
f2 = interp1(f2_ts.Time(:),squeeze(f2_ts.Data),t,'linear','extrap');

mdl = sym_dynamics();
U = repmat(double(mdl.u0(:)),1,numel(t));
U(3,:) = f1;  % f_BCS1 ABSOLUTA (Hz)
U(5,:) = f2;  % f_BCS2 ABSOLUTA (Hz)

fprintf('Reproduzindo frequencias no modelo nao linear DAE...\n');
[X,~] = simular_dae(mdl,t,U);
qnl = double(X(2,:));
qtr_nl_ws = timeseries(qnl(:),t(:),'Name','q_tr NL');
assignin('base','qtr_nl_ws',qtr_nl_ws);

% Importar resultado NL em uma terceira curva do Scope existente.
add_block('simulink/Sources/From Workspace',[novo '/qtr_NL_calculado'], ...
    'VariableName','qtr_nl_ws', ...
    'Position',[685 110 755 145]);
set_param([novo '/Mux_qtr'],'Inputs','3');
add_line(novo,'qtr_NL_calculado/1','Mux_qtr/3','autorouting','on');
save_system(novo,arq);

% Grafico MATLAB para conferir o desvio, ao lado do Scope do Simulink.
qft = interp1(qft_ts.Time(:),squeeze(qft_ts.Data),t,'linear');
qref = interp1(qref_ts.Time(:),squeeze(qref_ts.Data),t,'previous');
fig=figure('Color','w','Name','qtr: FT x NL (replay de frequencias)');
plot(t,qref,'k:','LineWidth',1.5); hold on;
plot(t,qft,'b','LineWidth',1.7);
plot(t,qnl,'r--','LineWidth',1.7);
legend('Referencia','FT reduzida','Nao linear (DAE)','Location','best');
xlabel('Tempo / s'); ylabel('q_{tr} / (m^3/h)'); grid on;
try
    exportgraphics(fig,fullfile(raiz,'outputs','comparacao_PI_FT_NL_replay.png'));
catch
    saveas(fig,fullfile(raiz,'outputs','comparacao_PI_FT_NL_replay.png'));
end
rmse = sqrt(mean((qft(:)-qnl(:)).^2));
fprintf('RMSE FT vs NL (mesmas frequencias): %.6g m3/h\n',rmse);

% Novo Run para Scope com os tres sinais, usando From Workspace.
sim(novo,'StopTime','500');
open_system(novo);
open_system([novo '/Scope_qtr']);
fprintf('Scope de 3 curvas disponivel em %s.\n',arq);
fprintf('Observacao: NL foi calculado fora do Simulink, nao fecha o PI.\n');
end
