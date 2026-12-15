%% 6. CONTROLABILIDADE E OBSERVABILIDADE - ENGF95
% Modelo linear em desvios dimensionais. Discretizacao ZOH para analise.
% Sequencia finita do notebook, generalizada para 5 entradas por pseudoinversa.
clearvars; close all;
raiz = configurar_projeto();
arquivo = fullfile(raiz,'outputs','modelo_linear.mat');
if ~isfile(arquivo), error('Execute antes etapa_2_linearizacao.m.'); end
s = load(arquivo,'lin'); lin = s.lin; n = lin.nomes;
A = lin.A; B = lin.B; C = lin.C; D = lin.D;
nx = size(A,1); nu = size(B,2);
[Ts,Ad,Bd,Cd,~] = carregar_discretizacao(raiz,lin);
Ctl = ctrb(Ad,Bd); sv_ctl = svd(Ctl); posto_ctl = rank(Ctl);
Ctl_cont = ctrb(A,B); posto_cont = rank(Ctl_cont); sv_ctl_cont = svd(Ctl_cont);
postos_individuais = zeros(1,nu);
for j = 1:nu, postos_individuais(j) = rank(ctrb(Ad,Bd(:,j))); end
% Sensores hipoteticos: P_man, q_tr, q_mean_1 e q_mean_2.
idx_med = [1 2 5 8]; Cm = Cd(idx_med,:);
Obsv = obsv(Ad,Cm); sv_obs = svd(Obsv); posto_obs = rank(Obsv);
Obsv_completa = obsv(Ad,Cd); posto_obs_completa = rank(Obsv_completa);
fprintf('\n=== ETAPA 6: CONTROLABILIDADE E OBSERVABILIDADE ===\n');
fprintf('Ts = %.12f s; nx = %d; entradas = %d\n',Ts,nx,nu);
fprintf('Posto numerico continuo bruto = %d/%d; ZOH = %d/%d\n',posto_cont,nx,posto_ctl,nx);
if posto_cont<nx
    warning('BCS:CondicionamentoContinuo', ...
        'O posto continuo sem escala pode ser afetado por condicionamento; nao concluir perda teorica.');
end
fprintf('Valores singulares da controlabilidade ZOH:\n'); disp(sv_ctl.');
for j = 1:nu
    fprintf('Entrada %s: posto numerico = %d/%d\n',n.u{j},postos_individuais(j),nx);
end
fprintf('Observabilidade: %d/%d sensores parciais; %d/%d todos estados\n',posto_obs,nx,posto_obs_completa,nx);
fprintf('Valores singulares de O parcial:\n'); disp(sv_obs.');
% Teste de posto: n blocos. Sequencia: N blocos para preservar 4 s.
T_horizonte_desejado = 4;
N = max(nx,round(T_horizonte_desejado/Ts));
x0 = zeros(nx,1);
x_alvo = [0.2;0.5;-0.1;0.1;0.25;-0.1;0.1;0.25];
e = x_alvo - Ad^N*x0;
escalas_u = [2;2;0.03;2;0.03]; Su = diag(escalas_u);
% CtlN_ponderada = [Bd*Su Ad*Bd*Su ...]; evita construir W gigante.
CtlN_ponderada = zeros(nx,nu*N); bloco = Bd*Su;
for i=1:N
    CtlN_ponderada(:,(i-1)*nu+(1:nu)) = bloco;
    bloco = Ad*bloco;
end
sv_horizonte = svd(CtlN_ponderada);
v = pinv(CtlN_ponderada)*e;
U_reversa = Su*reshape(v,nu,N); U = fliplr(U_reversa);
X = zeros(nx,N+1); X(:,1) = x0;
for k=1:N, X(:,k+1) = Ad*X(:,k)+Bd*U(:,k); end
erro_terminal = norm(X(:,end)-x_alvo,2);
fprintf('Horizonte: N = %d; tempo = %.9f s\n',N,N*Ts);
fprintf('Erro terminal = %.6e (norma em unidades mistas)\n',erro_terminal);
fprintf('Picos de entrada em desvio:\n'); disp(max(abs(U),[],2).');
if posto_ctl<nx || erro_terminal>1e-6*max(1,norm(x_alvo))
    warning('BCS:Alcancabilidade','Verifique posto, condicionamento e erro terminal.');
end
save(fullfile(raiz,'outputs','controlabilidade.mat'),'Ts','Ad','Bd','Cd', ...
    'Ctl','Ctl_cont','sv_ctl','sv_ctl_cont','posto_ctl','posto_cont','postos_individuais', ...
    'idx_med','Cm','Obsv','Obsv_completa','sv_obs','posto_obs','posto_obs_completa', ...
    'T_horizonte_desejado','N','x0','x_alvo','e','Su','CtlN_ponderada', ...
    'sv_horizonte','U_reversa','U','X','erro_terminal');
pasta = fullfile(raiz,'figures','controlabilidade'); if ~isfolder(pasta), mkdir(pasta); end
t = (0:N)*Ts; tu = (0:N-1)*Ts;
fig = figure('Color','w','Position',[40 50 1700 680]);
for i = 1:nx
    subplot(2,4,i); plot(t,X(i,:),'LineWidth',1.5); hold on;
    plot(t(end),x_alvo(i),'kx','LineWidth',1.6,'MarkerSize',8);
    title(n.x{i},'Interpreter','none'); xlabel('Tempo / s');
    ylabel(sprintf('Desvio / %s',n.x_units{i})); grid on;
    if i==1, legend('Trajetoria','Alvo','Location','best'); end
end
ok_estados = salvar_figura(fig,fullfile(pasta,'controlabilidade_estados.png'));
fig = figure('Color','w','Position',[40 50 1700 650]);
for j = 1:nu
    subplot(2,3,j); stairs([tu t(end)],[U(j,:) U(j,end)],'LineWidth',1.5);
    title(n.u{j},'Interpreter','none'); xlabel('Tempo / s');
    ylabel(sprintf('Desvio / %s',n.u_units{j})); grid on;
end
ok_entradas = salvar_figura(fig,fullfile(pasta,'controlabilidade_entradas.png'));
pasta_latex = fullfile(fileparts(raiz),'Latex','figuras');
if isfolder(pasta_latex)
    arquivos = {'controlabilidade_estados.png','controlabilidade_entradas.png'};
    sucesso = [ok_estados ok_entradas];
    for j = 1:numel(arquivos)
        origem = fullfile(pasta,arquivos{j});
        if sucesso(j), copyfile(origem,fullfile(pasta_latex,arquivos{j})); end
    end
end
