%% 7. FILTRO DE KALMAN - ESTIMACAO DAS VAZOES
% Um unico ensaio. Apenas pressoes de estado sao medidas.
% O filtro mantem oito estados; exibe pressoes medidas e vazoes estimadas.
clearvars; close all;
raiz = configurar_projeto(); arquivo = fullfile(raiz,'outputs','modelo_linear.mat');
if ~isfile(arquivo), error('Execute antes etapa_2_linearizacao.m.'); end
s = load(arquivo,'lin'); lin = s.lin; n = lin.nomes;
A = lin.A; B = lin.B; C = lin.C; D = lin.D;
nx = size(A,1); nu = size(B,2);
[Ts,Ad,Bd,Cd,Dd] = carregar_discretizacao(raiz,lin);
idx_med = [1 3 4 6 7]; idx_q = [2 5 8];
Cm = Cd(idx_med,:); Dm = Dd(idx_med,:); ny = numel(idx_med);
Obsv = obsv(Ad,Cm); sv_obs = svd(Obsv); posto_obs = rank(Obsv);
fprintf('\n=== ETAPA 7: FILTRO DE KALMAN ===\n');
fprintf('Sensores hipoteticos: '); fprintf('%s ',n.x{idx_med}); fprintf('\n');
fprintf('Vazoes nao medidas: '); fprintf('%s ',n.x{idx_q}); fprintf('\n');
fprintf('Posto de observabilidade = %d/%d; sigma_min = %.6e\n',posto_obs,nx,min(sv_obs));
if posto_obs < nx, warning('BCS:Observabilidade','Posto numerico incompleto.'); end
% Intensidade continua hipotetica Qc derivada de parametros anteriores.
% T_ref_ruido NAO e o periodo de amostragem da simulacao.
T_ref_ruido = 0.5;
sigma_ref = [0.001;0.002;0.001;0.001;0.002;0.001;0.001;0.002];
Q_ref = diag(sigma_ref.^2); Qc = Q_ref/T_ref_ruido;
% Discretiza Qc em subintervalos para evitar expm instavel com polos rapidos.
N_ruido = max(1,ceil(Ts*max(abs(eig(A)))/2));
dt_ruido = Ts/N_ruido; Ar = expm(A*dt_ruido);
Mr = expm([A Qc; zeros(nx) -A.']*dt_ruido);
Qr = Mr(1:nx,nx+1:2*nx)*Ar.'; Qr = (Qr+Qr.')/2;
Q = zeros(nx);
for j_ruido=1:N_ruido, Q = Ar*Q*Ar.' + Qr; end
Q = (Q+Q.')/2;
[Lw,pchol] = chol(Q,'lower');
if pchol~=0, error('BCS:Covariancia','Qd nao e definida positiva numericamente.'); end
sigma_v = 0.005*ones(ny,1); R = diag(sigma_v.^2);
% Mesmo descasamento por segundo que 1.01 a cada T_ref_ruido segundos.
beta_modelo = log(1.01)/T_ref_ruido;
Ao = exp(beta_modelo*Ts)*Ad; Bo = Bd; Co = Cm; Do = Dm;
rng(42,'twister'); T_final = 500;
nsim = ceil(T_final/Ts)+1; t = (0:nsim-1)*Ts;
Xp = zeros(nx,nsim); Xo = zeros(nx,nsim); Ym = zeros(ny,nsim);
Yo = zeros(ny,nsim); U = zeros(nu,nsim-1);
Xp(:,1) = 0.2*ones(nx,1); Xo(:,1) = -0.2*ones(nx,1);
Ym(:,1) = Cm*Xp(:,1) + sigma_v.*randn(ny,1); Yo(:,1) = Co*Xo(:,1);
P = 0.1*eye(nx); K = zeros(nx,ny);
for k = 1:nsim-1
    if t(k)>=30, U(2,k) = 2; end
    Xp(:,k+1) = Ad*Xp(:,k) + Bd*U(:,k) + Lw*randn(nx,1);
    Ym(:,k+1) = Cm*Xp(:,k+1) + Dm*U(:,k) + sigma_v.*randn(ny,1);
    xp = Ao*Xo(:,k) + Bo*U(:,k);
    Pp = Ao*P*Ao.' + Q;
    K = (Pp*Co.')/(Co*Pp*Co.' + R);
    Xo(:,k+1) = xp + K*(Ym(:,k+1)-Co*xp-Do*U(:,k));
    % Forma de Joseph: preserva simetria e robustez numerica de P.
    I_KC = eye(nx)-K*Co;
    P = I_KC*Pp*I_KC.' + K*R*K.'; P = (P+P.')/2;
    Yo(:,k+1) = Co*Xo(:,k+1) + Do*U(:,k);
end
% Erros em relacao ao estado simulado (inacessivel em campo).
% Pressao medida e estimada sao conceitos distintos; vazao nao e medida.
janela = t>=50 & t<=T_final;
erro_estimacao = Xp - Xo;
erro_medicao = Xp(idx_med,:) - Ym;
rmse = sqrt(mean(erro_estimacao(:,janela).^2,2));
rmse_medicao = sqrt(mean(erro_medicao(:,janela).^2,2));
fprintf('RMSE entre 50 e %.1f s (simulacao):\n',t(end));
fprintf('  Estado          RMSE estimacao   RMSE medicao     Unidade\n');
variavel = cell(nx,1); unidade = cell(nx,1); categoria = cell(nx,1);
rmse_med_por_estado = NaN(nx,1);
for i=1:nx
    variavel{i} = n.x{i}; unidade{i} = n.x_units{i};
    j = find(idx_med==i,1);
    if isempty(j)
        categoria{i} = 'vazao_nao_medida';
        fprintf('  %-15s %14.6g %16s  %s\n',n.x{i},rmse(i),'nao medida',n.x_units{i});
    else
        categoria{i} = 'pressao_medida';
        rmse_med_por_estado(i) = rmse_medicao(j);
        fprintf('  %-15s %14.6g %16.6g  %s\n',n.x{i},rmse(i),rmse_medicao(j),n.x_units{i});
    end
end
metricas = table(variavel,categoria,unidade,rmse,rmse_med_por_estado, ...
    'VariableNames',{'Estado','Categoria','Unidade','RMSE_estimacao','RMSE_medicao'});
writetable(metricas,fullfile(raiz,'outputs','kalman_rmse.csv'));
save(fullfile(raiz,'outputs','filtro_kalman.mat'),'Ts','t','idx_med','idx_q','Cm','Dm', ...
    'Ad','Bd','Ao','Bo','Co','Do','Obsv','sv_obs','posto_obs','Q','R', ...
    'T_ref_ruido','sigma_ref','Q_ref','Qc','Lw','beta_modelo','sigma_v', ...
    'N_ruido','dt_ruido', ...
    'T_final','Xp','Xo','Ym','Yo','U','K','P','rmse', ...
    'erro_estimacao','erro_medicao','rmse_medicao','janela');
pasta = fullfile(raiz,'figures','filtro_kalman'); if ~isfolder(pasta), mkdir(pasta); end
passo = max(1,ceil(nsim/2500)); evento = find(t>=30,1);
sel = unique([1:passo:nsim, nsim, max(1,evento-1), evento]); % somente desenho
fig = figure('Color','w','Position',[40 100 1700 520]);
for j=1:numel(idx_q)
    i=idx_q(j);
    subplot(1,3,j); plot(t(sel),Xp(i,sel),'k-','LineWidth',1.1); hold on;
    plot(t(sel),Xo(i,sel),'--','LineWidth',1.3);
    title(n.x{i},'Interpreter','none'); xlabel('Tempo / s');
    ylabel(sprintf('Desvio / %s',n.x_units{i})); grid on;
    if j==1, legend('Estado simulado','Estimativa','Location','best'); end
end
ok_figura = salvar_figura(fig,fullfile(pasta,'kalman_vazoes.png'));
pasta_latex = fullfile(fileparts(raiz),'Latex','figuras');
if isfolder(pasta_latex) && ok_figura
    copyfile(fullfile(pasta,'kalman_vazoes.png'),fullfile(pasta_latex,'kalman_vazoes.png'));
end
fprintf('Figura salva em figures/filtro_kalman/kalman_vazoes.png\n');

% Os graficos adicionais usam as mesmas trajetorias e a mesma realizacao.
% Amostras omitidas apenas no desenho: as metricas usam todas as amostras.
fig2 = figure('Color','w','Position',[30 40 1700 1000]);
for i=1:nx
    subplot(4,2,i);
    hreal = plot(t(sel),Xp(i,sel),'k-','LineWidth',1.1); hold on;
    hest = plot(t(sel),Xo(i,sel),'b--','LineWidth',1.1);
    j = find(idx_med==i,1);
    if ~isempty(j)
        hmed = plot(t(sel),Ym(j,sel),'.','Color',[0.7 0.7 0.7],'MarkerSize',3);
        legend([hreal hest hmed],{'Estado simulado','Estimativa interna','Medicao'},'Location','best');
    else
        legend([hreal hest],{'Estado simulado','Estimativa de vazao'},'Location','best');
    end
    title(sprintf('%s | RMSE estimacao: %.4g %s',n.x{i},rmse(i),n.x_units{i}), 'Interpreter','none');
    xlabel('Tempo / s'); ylabel(sprintf('Desvio / %s',n.x_units{i})); grid on;
end
ok_fig2 = salvar_figura(fig2,fullfile(pasta,'kalman_estados_medidos.png'));
fig3 = figure('Color','w','Position',[50 50 1700 1000]);
for i=1:nx
    subplot(4,2,i);
    hest = plot(t(sel),erro_estimacao(i,sel),'b-','LineWidth',1.0); hold on;
    j = find(idx_med==i,1);
    if ~isempty(j)
        hmed = plot(t(sel),erro_medicao(j,sel),'.','Color',[0.7 0.7 0.7],'MarkerSize',3);
        legend([hest hmed],{'Simulado - estimado','Simulado - medido'},'Location','best');
    else
        legend(hest,{'Simulado - estimado'},'Location','best');
    end
    title(sprintf('%s | RMSE estimacao: %.4g %s',n.x{i},rmse(i),n.x_units{i}), 'Interpreter','none');
    xlabel('Tempo / s'); ylabel(sprintf('Erro / %s',n.x_units{i})); grid on;
end
ok_fig3 = salvar_figura(fig3,fullfile(pasta,'kalman_erros.png'));
if isfolder(pasta_latex)
    if ok_fig2, copyfile(fullfile(pasta,'kalman_estados_medidos.png'),fullfile(pasta_latex,'kalman_estados_medidos.png')); end
    if ok_fig3, copyfile(fullfile(pasta,'kalman_erros.png'),fullfile(pasta_latex,'kalman_erros.png')); end
end
fprintf('Graficos dos estados e erros em figures/filtro_kalman/.\n');
fprintf('Metricas em outputs/kalman_rmse.csv.\n');
