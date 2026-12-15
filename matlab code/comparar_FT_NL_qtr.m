%% COMPARACAO: DAE NAO LINEAR x FTs (ORIGINAL E 1a ORDEM)
% Modelo de dois pocos BCS. Saida: q_tr (segundo estado diferencial).
% Entradas avaliadas separadamente: f_BCS_1 e f_BCS_2.
%
% Requisitos: configurar_projeto.m, sym_dynamics.m, simular_dae.m,
%             e o arquivo outputs/modelo_linear.mat da etapa 2.
% Rode primeiro a etapa_2_linearizacao.m caso o arquivo nao exista.
%
% As FTs descrevem DESVIOS: Delta_q = G(s)*Delta_f.
% Para comparar com a planta NL, reconstroi-se q = q_ss + Delta_q.

clearvars; close all; clc;

%% 1) Carregamento do ponto de operacao e modelo
raiz = configurar_projeto();
arquivo = fullfile(raiz, 'outputs', 'modelo_linear.mat');
if ~isfile(arquivo)
    error(['Arquivo nao encontrado: %s\n', ...
           'Execute antes etapa_2_linearizacao.m.'], arquivo);
end
S = load(arquivo, 'lin');
lin = S.lin;
mdl = sym_dynamics();

% A ordem de entradas e estados e a mesma das etapas anteriores.
% lin.B tem 5 colunas: [f_BP f_BCS1 alpha1 f_BCS2 alpha2]
% mdl.u0 inclui tambem p_topside (nao manipulada na linearizacao).
col_B = [2 4];                    % colunas de f_BCS1 e f_BCS2 em B
idx_U = lin.nomes.idx_u(col_B);   % indices correspondentes em mdl.u0
idx_q = 2;                        % segundo estado: q_tr
q_ss = lin.x_ss(idx_q);

assert(size(lin.A,1)==8, 'Esperava-se um modelo com 8 estados.');
assert(size(lin.B,2)>=4, 'B nao possui as colunas das duas BCS.');
assert(all(idx_U<=numel(mdl.u0)), 'Indices de entrada incompatíveis.');

% Verificar que o ponto de operacao e coerente entre as rotinas.
if isfield(lin,'u_ss') && numel(lin.u_ss)>=4
    u_lin = lin.u_ss(col_B);
    u_nl = mdl.u0(idx_U);
    diferenca = max(abs(u_lin(:) - u_nl(:))); 
    if diferenca > 1e-6
        warning(['O ponto de operacao de lin e mdl pode ser diferente ', ...
                 '(maxima diferenca nas frequencias = %.4g Hz).'], diferenca);
    end
end

%% 2) Geracao das duas FTs a partir de A, B e C (sem termo direto)
G = cell(1,2);
Gr = cell(1,2);
for j = 1:2
    % O quarto argumento zero de ss() significa ausencia de transmissao
    % direta; nao utiliza a matriz D de lin.
    sistema = ss(lin.A, lin.B(:,col_B(j)), lin.C(idx_q,:), 0);
    G{j} = minreal(tf(sistema), 1e-5);

    % Reducao adicional de primeira ordem por ganho DC e declive em s=0.
    [num,den] = tfdata(G{j},'v');
    ganho = dcgain(G{j});
    tau = den(end-1)/den(end) - num(end-1)/num(end);
    if ~isfinite(tau) || tau<=0
        error('A reducao de primeira ordem nao e valida para a BCS %d.',j);
    end
    Gr{j} = tf(ganho,[tau 1]);

    fprintf('\n=================================================\n');
    fprintf('FT BCS %d -> q_tr (modelo original):\n',j);
    disp(G{j});
    fprintf('FT aproximada de primeira ordem:\n');
    disp(Gr{j});
    fprintf('Ganho DC = %.6f; constante de tempo = %.3f s\n',ganho,tau);
end

%% 3) Experimentos: pulsos pequenos e maiores, isolados por bomba
% Cada teste inicia do ponto estacionario, altera UMA frequencia e retorna
% a ela no instante t=420 s. A outra BCS permanece nominal.
t = linspace(0,800,801);         % vetor linha para simular_dae
t_lsim = t(:);                    % vetor coluna para lsim
t_inicio = 20;
t_retorno = 420;
amplitudes_pedidas = [2 10];     % Hz (sinais podem ser invertidos perto de 65 Hz)

pasta_fig = fullfile(raiz,'figures','comparacao');
pasta_out = fullfile(raiz,'outputs');
if ~exist(pasta_fig,'dir'), mkdir(pasta_fig); end
if ~exist(pasta_out,'dir'), mkdir(pasta_out); end

resumo = zeros(numel(amplitudes_pedidas)*2, 7);
% colunas: BCS, Delta_f, RMSE_original, erroMax_original,
%          RMSE_1ordem, erroMax_1ordem, erroRelMax_original_pct
resultados = struct([]);
r = 0;

for k = 1:numel(amplitudes_pedidas)
    figura = figure('Color','w', 'Name',sprintf('FT vs NL - teste %d',k), ...
                    'Position',[60 40 1420 850]);

    for j = 1:2
        % Perfil completo de entradas absolutas, igual a etapa 2.
        U = repmat(mdl.u0(:),1,numel(t));
        idx = idx_U(j);
        f0 = mdl.u0(idx);
        amplitude = amplitudes_pedidas(k);

        % Manter o pulso entre 35 e 65 Hz. Se nao couber para cima,
        % aplicar a mesma amplitude para baixo.
        if f0 + amplitude > 65
            amplitude = -amplitude;
        end
        if (f0+amplitude < 35) || (f0+amplitude > 65)
            error('Nao e possivel aplicar o teste de %g Hz na BCS %d.', ...
                  amplitudes_pedidas(k),j);
        end
        mascara = t>=t_inicio & t<t_retorno;
        U(idx,mascara) = f0 + amplitude;

        % 3a) Planta NAO LINEAR completa, com uma entrada perturbada.
        [X_nl,~] = simular_dae(mdl,t,U);
        q_nl = X_nl(idx_q,:).';

        % 3b) Mesma entrada, em desvio, nas duas FTs desta BCS.
        delta_f = (U(idx,:) - f0).';
        q_ft = q_ss + lsim(G{j},delta_f,t_lsim);
        q_1ordem = q_ss + lsim(Gr{j},delta_f,t_lsim);

        % Erros calculados na mesma base de tempo e nas mesmas unidades.
        e_ft = q_ft-q_nl;
        e_1ordem = q_1ordem-q_nl;
        rmse_ft = sqrt(mean(e_ft.^2));
        rmse_1ordem = sqrt(mean(e_1ordem.^2));
        erroMax_ft = max(abs(e_ft));
        erroMax_1ordem = max(abs(e_1ordem));
        variacao_nl = max(abs(q_nl-q_ss));
        erroRel = 100*erroMax_ft/max(variacao_nl,eps);

        r = r+1;
        resumo(r,:) = [j, amplitude, rmse_ft, erroMax_ft, ...
                      rmse_1ordem, erroMax_1ordem, erroRel];
        resultados(r).BCS = j;
        resultados(r).amplitude_Hz = amplitude;
        resultados(r).t = t_lsim;
        resultados(r).frequencia_Hz = U(idx,:).';
        resultados(r).q_NL_m3h = q_nl;
        resultados(r).q_FT_original_m3h = q_ft;
        resultados(r).q_FT_1ordem_m3h = q_1ordem;
        resultados(r).erro_FT = e_ft;
        resultados(r).erro_1ordem = e_1ordem;

        % Linha 1: perturbacao aplicada
        subplot(3,2,j);
        stairs(t, U(idx,:), 'LineWidth', 1.5);
        ylabel(sprintf('f_{BCS,%d} / Hz',j));
        title(sprintf('BCS %d: pulso de %+g Hz',j,amplitude));
        xlim([t(1),t(end)]); grid on;

        % Linha 2: tres previsoes da vazao absoluta
        subplot(3,2,2+j);
        plot(t,q_nl,'k','LineWidth',1.7); hold on;
        plot(t,q_ft,'--','LineWidth',1.5);
        plot(t,q_1ordem,':','LineWidth',1.7);
        ylabel('q_{tr} / (m^3/h)');
        legend('Nao linear (DAE)','FT original','FT 1a ordem', ...
               'Location','best');
        xlim([t(1),t(end)]); grid on;

        % Linha 3: diferencas em relacao ao modelo NL
        subplot(3,2,4+j);
        plot(t,e_ft,'LineWidth',1.5); hold on;
        plot(t,e_1ordem,'--','LineWidth',1.5);
        yline(0,':');
        xlabel('Tempo / s');
        ylabel('Erro de vazao / (m^3/h)');
        legend('FT original - NL','FT 1a ordem - NL', ...
               'Location','best');
        xlim([t(1),t(end)]); grid on;

        fprintf(['Teste BCS %d, pulso %+g Hz | FT original: RMSE=%.5f, ', ...
                 'erro max=%.5f m3/h | FT 1a ordem: RMSE=%.5f, ', ...
                 'erro max=%.5f m3/h\n'], ...
                 j,amplitude,rmse_ft,erroMax_ft,rmse_1ordem,erroMax_1ordem);
    end

    nomefig = fullfile(pasta_fig,sprintf('FT_vs_NL_qtr_teste_%d.png',k));
    try
        exportgraphics(figura,nomefig,'Resolution',180);
    catch
        saveas(figura,nomefig);
    end
end

%% 4) Resumo e exportacao
Resumo = array2table(resumo, 'VariableNames', ...
    {'BCS','DeltaF_Hz','RMSE_FT','ErroMax_FT', ...
     'RMSE_1ordem','ErroMax_1ordem','ErroRelMax_FT_pct'});
disp(' ');
disp('RESUMO - ERROS EM m3/h:');
disp(Resumo);

save(fullfile(pasta_out,'comparacao_FT_NL_qtr.mat'), ...
    'G','Gr','Resumo','resultados','q_ss');
writetable(Resumo,fullfile(pasta_out,'comparacao_FT_NL_qtr.csv'));
fprintf('\nGraficos: %s\n',pasta_fig);
fprintf('Dados: %s\n',pasta_out);
