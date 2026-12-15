%% 8. PROJETO POR ALOCACAO DE POLOS - ENGF95
% Regulador e realimentacao de estados com integral, no modelo linear MIMO.
clearvars; close all;
raiz = configurar_projeto(); arquivo = fullfile(raiz,'outputs','modelo_linear.mat');
if ~isfile(arquivo), error('Execute antes etapa_2_linearizacao.m.'); end
s = load(arquivo,'lin'); lin = s.lin; n = lin.nomes;
A = lin.A; B = lin.B; C = lin.C; nx = size(A,1); nu = size(B,2);
[Ts,Ad,Bd,Cd,~] = carregar_discretizacao(raiz,lin);
idx_y = [1 2]; Cr = Cd(idx_y,:); ny = size(Cr,1);
% Todos os polos sao distintos. Valores didaticos em 1/s, mapeados por ZOH.
taxas_reg = [12 10 2 0.8 0.65 0.5 0.3 0.2];
polos_reg = exp(-Ts*taxas_reg);
posto_reg = rank(ctrb(Ad,Bd));
if posto_reg<nx, error('BCS:Projeto','Sistema discreto nao possui posto numerico suficiente.'); end
K_reg = place(Ad,Bd,polos_reg); eig_reg = eig(Ad-Bd*K_reg);
% Experimento do notebook: perturbacao aditiva na entrada do processo.
T_final = 300; t = (0:ceil(T_final/Ts))*Ts; N = numel(t); Xreg = zeros(nx,N); Ureg = zeros(nu,N-1);
Xreg(1,1) = 0.5;
for k=1:N-1
    de = zeros(nu,1); if t(k)>=30, de(1) = 0.2; end
    Ureg(:,k) = -K_reg*Xreg(:,k) + de;
    Xreg(:,k+1) = Ad*Xreg(:,k) + Bd*Ureg(:,k);
end
Yreg = Cr*Xreg;
% Integra exatamente ds/dt = r - Cr*x - d sob ZOH.
Ai = [A zeros(nx,ny); -Cr zeros(ny,ny)];
Bi = [B; zeros(ny,nu)]; Er = [zeros(nx,ny); eye(ny)];
Ci = [Cr zeros(ny,ny)];
sys_aug = c2d(ss(Ai,[Bi Er],Ci,zeros(ny,nu+ny)),Ts,'zoh');
Aid = sys_aug.A; Bid = sys_aug.B(:,1:nu); Erd = sys_aug.B(:,nu+1:end);
posto_aug = rank(ctrb(Aid,Bid));
if posto_aug<nx+ny, error('BCS:Projeto','Sistema aumentado nao possui posto numerico suficiente.'); end
taxas_aug = [12 10 2 0.9 0.75 0.6 0.45 0.3 0.16 0.12];
polos_aug = exp(-Ts*taxas_aug);
K_aug = place(Aid,Bid,polos_aug); Kp = K_aug(:,1:nx); Ki = -K_aug(:,nx+1:end);
eig_aug = eig(Aid-Bid*K_aug);
% r e d constantes em cada intervalo; d e vies aditivo da medicao.
Xa = zeros(nx+ny,N); Ua = zeros(nu,N-1); Ya = zeros(ny,N); Rref = zeros(ny,N);
Xa(1,1) = 0.5;
for k=1:N-1
    r = zeros(ny,1); d = zeros(ny,1);
    if t(k)>=30, r = [0.3;0.4]; end
    if t(k)>=150, d = [-0.05;-0.05]; end
    Rref(:,k) = r; Ya(:,k) = Cr*Xa(1:nx,k) + d;
    Ua(:,k) = -K_aug*Xa(:,k);
    Xa(:,k+1) = Aid*Xa(:,k) + Bid*Ua(:,k) + Erd*(r-d);
end
Rref(:,N) = [0.3;0.4]; Ya(:,N) = Cr*Xa(1:nx,N) + [-0.05;-0.05];
err_final = Rref(:,N)-Ya(:,N);
fprintf('\n=== ETAPA 8: REGULADOR E CONTROLE INTEGRAL ===\n');
fprintf('Ts = %.12f s; duracao = %.6f s\n',Ts,t(end));
fprintf('Posto regulador = %d/%d; posto aumentado = %d/%d\n',posto_reg,nx,posto_aug,nx+ny);
fprintf('Raio espectral regulador = %.9f; aumentado = %.9f\n',max(abs(eig_reg)),max(abs(eig_aug)));
fprintf('Polos reais obtidos - regulador:\n'); disp(eig_reg.');
fprintf('Polos reais obtidos - aumentado:\n'); disp(eig_aug.');
fprintf('Erro terminal de saida medida: '); disp(err_final.');
fprintf('Pico de acoes em desvio: '); disp(max(abs(Ua),[],2).');
if max(abs(eig_reg))>=1 || max(abs(eig_aug))>=1
    warning('BCS:Polos','Malha projetada nao e assintoticamente estavel.');
end
u_nom = lin.u_ss(:);
alpha_abs = bsxfun(@plus,u_nom([3 5]),Ua([3 5],:));
if any(alpha_abs(:)<0 | alpha_abs(:)>1)
    warning('BCS:Valvula','Abertura simulada fora de [0,1]; nao ha saturacao.');
end
save(fullfile(raiz,'outputs','projeto_controlador.mat'),'Ts','t','T_final','alpha_abs','Cr','Ad','Bd', ...
    'taxas_reg','polos_reg','K_reg','eig_reg','Xreg','Ureg','Yreg', ...
    'Ai','Bi','Er','Ci','Aid','Bid','Erd','taxas_aug','polos_aug', ...
    'K_aug','Kp','Ki','eig_aug','Xa','Ua','Ya','Rref','err_final');
pasta = fullfile(raiz,'figures','projeto_controlador'); if ~isfolder(pasta), mkdir(pasta); end
passo = max(1,ceil(N/2500)); i30 = find(t>=30,1); i150 = find(t>=150,1);
sel = unique([1:passo:N,N,max(1,i30-1),i30,max(1,i150-1),i150]); % somente desenho
fig = figure('Color','w','Position',[40 50 1500 660]);
for i=1:ny
    subplot(2,2,i); plot(t(sel),Yreg(i,sel),'LineWidth',1.5); grid on;
    title(['Regulador: ' n.x{i}],'Interpreter','none'); xlabel('Tempo / s');
    ylabel(sprintf('Desvio / %s',n.x_units{i}));
    subplot(2,2,2+i); plot(t(sel),Ya(i,sel),'LineWidth',1.5); hold on;
    stairs(t(sel),Rref(i,sel),'k--','LineWidth',1.2); grid on;
    title(['Integral: ' n.x{i}],'Interpreter','none'); xlabel('Tempo / s');
    ylabel(sprintf('Desvio / %s',n.x_units{i}));
    if i==1, legend('Saida medida','Referencia','Location','best'); end
end
ok_saidas = salvar_figura(fig,fullfile(pasta,'projeto_controlador_saidas.png'));
sel_u = unique([sel(sel<N) N-1]);
fig = figure('Color','w','Position',[40 50 1700 650]);
for j=1:nu
    subplot(2,3,j); stairs([t(sel_u) t(end)],[Ua(j,sel_u) Ua(j,end)],'LineWidth',1.4);
    grid on; title(n.u{j},'Interpreter','none'); xlabel('Tempo / s');
    ylabel(sprintf('Desvio / %s',n.u_units{j}));
end
ok_entradas = salvar_figura(fig,fullfile(pasta,'projeto_controlador_entradas.png'));
pasta_latex = fullfile(fileparts(raiz),'Latex','figuras');
if isfolder(pasta_latex)
    arquivos = {'projeto_controlador_saidas.png','projeto_controlador_entradas.png'};
    sucesso = [ok_saidas ok_entradas];
    for j = 1:numel(arquivos)
        origem = fullfile(pasta,arquivos{j});
        if sucesso(j), copyfile(origem,fullfile(pasta_latex,arquivos{j})); end
    end
end
