%% 7. FILTRO DE KALMAN DISCRETO - ENGF95
% Predicao e atualizacao recursivas; sensores parciais hipoteticos.
clearvars; close all;
raiz = configurar_projeto(); arquivo = fullfile(raiz,'outputs','modelo_linear.mat');
if ~isfile(arquivo), error('Execute antes etapa_2_linearizacao.m.'); end
s = load(arquivo,'lin'); lin = s.lin; n = lin.nomes;
A = lin.A; B = lin.B; C = lin.C; D = lin.D;
nx = size(A,1); nu = size(B,2);
[Ts,Ad,Bd,Cd,Dd] = carregar_discretizacao(raiz,lin);
idx_med = [1 2 5 8]; Cm = Cd(idx_med,:); Dm = Dd(idx_med,:); ny = numel(idx_med);
Obsv = obsv(Ad,Cm); sv_obs = svd(Obsv); posto_obs = rank(Obsv);
fprintf('\n=== ETAPA 7: FILTRO DE KALMAN ===\n');
fprintf('Sensores hipoteticos: '); fprintf('%s ',n.x{idx_med}); fprintf('\n');
fprintf('Posto de observabilidade = %d/%d; sigma_min = %.6e\n',posto_obs,nx,min(sv_obs));
if posto_obs < nx, warning('BCS:Observabilidade','Posto numerico incompleto.'); end
% Intensidade continua hipotetica Qc derivada de parametros anteriores.
% T_ref_ruido NAO e o periodo de amostragem da simulacao.
T_ref_ruido = 0.5;
sigma_ref = [0.01;0.02;0.01;0.01;0.02;0.01;0.01;0.02];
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
sigma_v = [0.05;0.10;0.10;0.10]; R = diag(sigma_v.^2);
% Mesmo descasamento por segundo que 1.01 a cada T_ref_ruido segundos.
beta_modelo = log(1.01)/T_ref_ruido;
Ao = exp(beta_modelo*Ts)*Ad; Bo = Bd; Co = Cm; Do = Dm;
rng(42,'twister'); T_final = 200;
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
% Janela explicita: nao e erro de observacao de campo.
janela = t>=50 & t<=T_final; rmse = sqrt(mean((Xp(:,janela)-Xo(:,janela)).^2,2));
fprintf('RMSE entre 50 e %.1f s:\n',t(end));
for i=1:nx, fprintf('  %s = %.6g %s\n',n.x{i},rmse(i),n.x_units{i}); end
save(fullfile(raiz,'outputs','filtro_kalman.mat'),'Ts','t','idx_med','Cm','Dm', ...
    'Ad','Bd','Ao','Bo','Co','Do','Obsv','sv_obs','posto_obs','Q','R', ...
    'T_ref_ruido','sigma_ref','Q_ref','Qc','Lw','beta_modelo','sigma_v', ...
    'N_ruido','dt_ruido', ...
    'T_final','Xp','Xo','Ym','Yo','U','K','P','rmse');
pasta = fullfile(raiz,'figures','filtro_kalman'); if ~isfolder(pasta), mkdir(pasta); end
passo = max(1,ceil(nsim/2500)); evento = find(t>=30,1);
sel = unique([1:passo:nsim, nsim, max(1,evento-1), evento]); % somente desenho
fig = figure('Color','w','Position',[40 50 1700 680]);
for i=1:nx
    subplot(2,4,i); plot(t(sel),Xp(i,sel),'k-','LineWidth',1.1); hold on;
    plot(t(sel),Xo(i,sel),'--','LineWidth',1.3);
    j = find(idx_med==i,1);
    if ~isempty(j), plot(t(sel),Ym(j,sel),'.','Color',[0.65 0.65 0.65],'MarkerSize',3); end
    title(n.x{i},'Interpreter','none'); xlabel('Tempo / s');
    ylabel(sprintf('Desvio / %s',n.x_units{i})); grid on;
    if i==1, legend('Estado simulado','Estimativa','Medicao','Location','best'); end
end
ok_figura = salvar_figura(fig,fullfile(pasta,'filtro_kalman_estados.png'));
pasta_latex = fullfile(fileparts(raiz),'Latex','figuras');
if isfolder(pasta_latex) && ok_figura
    copyfile(fullfile(pasta,'filtro_kalman_estados.png'),fullfile(pasta_latex,'filtro_kalman_estados.png'));
end
