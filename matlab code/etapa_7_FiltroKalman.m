%% 7. FILTRO DE KALMAN: ESTIMACAO DE VAZOES SEM MEDIDORES DE VAZAO
% Simulacao linear hipotetica: cinco pressoes medidas; entradas conhecidas.
% Comparacao pareada: mesmos ruidos e entradas para todos os filtros e cenarios.
clearvars; close all;
raiz = configurar_projeto(); arq = fullfile(raiz,'outputs','modelo_linear.mat');
if ~isfile(arq), error('Execute antes etapa_2_linearizacao.m.'); end
s=load(arq,'lin'); lin=s.lin; n=lin.nomes; A=lin.A; nx=size(A,1); nu=size(lin.B,2);
[Ts,Ad,Bd,Cd,Dd]=carregar_discretizacao(raiz,lin);
idx_med=[1 3 4 6 7]; idx_q=[2 5 8]; Cm=Cd(idx_med,:); Dm=Dd(idx_med,:); ny=numel(idx_med);
Obsv=obsv(Ad,Cm); sv_obs=svd(Obsv); posto_obs=rank(Obsv);
fprintf('\n=== ETAPA 7: ESTIMACAO DE VAZOES POR PRESSOES ===\n');
fprintf('Sensores hipoteticos: '); fprintf('%s ',n.x{idx_med}); fprintf('\n');
fprintf('Vazoes nao medidas: '); fprintf('%s ',n.x{idx_q}); fprintf('\n');
fprintf('Observabilidade: %d/%d; sigma_min = %.6g; condicionamento = %.6g\n',posto_obs,nx,min(sv_obs),max(sv_obs)/min(sv_obs));
if posto_obs<nx, warning('BCS:Observabilidade','Posto numerico incompleto.'); end
% Apenas os cinco estados de pressao sao medidos; nao se usam pressoes algebricas.
% Ruido de processo e de medicao reduzido: desvio padrao 10x menor que no ensaio anterior.
% Qc e R sao covariancias: seus valores passam a ser 100x menores.
% Ruido da planta mantido fixo entre os ensaios; Qf e ajustada no filtro.
T_ref_ruido=0.5; sigma_ref=[0.001;0.002;0.001;0.001;0.002;0.001;0.001;0.002];
Qc=diag(sigma_ref.^2)/T_ref_ruido;
N_ruido=max(1,ceil(Ts*max(abs(eig(A)))/2)); dt=Ts/N_ruido; Ar=expm(A*dt);
M=expm([A Qc; zeros(nx) -A.']*dt); Qr=M(1:nx,nx+1:2*nx)*Ar.'; Qr=(Qr+Qr.')/2;
Q=zeros(nx); for j=1:N_ruido, Q=Ar*Q*Ar.'+Qr; end; Q=(Q+Q.')/2;
[Lw,pchol]=chol(Q,'lower'); if pchol~=0, error('BCS:Covariancia','Qd nao positiva definida.'); end
sigma_v=0.005*ones(ny,1); R=diag(sigma_v.^2); fatores_Q=[0.1 1 10]; nf=3;
T_final=500; nsim=round(T_final/Ts)+1; t=(0:nsim-1)*Ts; janela=t>=50 & t<=T_final;
if ~any(janela), error('BCS:Janela','Janela de 50 s ate o tempo final vazia.'); end
N_real=20; U=zeros(nu,nsim-1); U(2,t(1:end-1)>=30)=2; U(4,t(1:end-1)>=80)=-1; U(1,t(1:end-1)>=120)=1;
% Calculo deterministico dos ganhos uma unica vez: mesmos para todos os testes.
Kg=zeros(nx,ny,nsim,nf); I=eye(nx);
for f=1:nf
 P=0.1*I;
 for k=1:nsim-1
  Pp=Ad*P*Ad.'+fatores_Q(f)*Q; K=(Pp*Cm.')/(Cm*Pp*Cm.'+R); Kg(:,:,k+1,f)=K;
  IK=I-K*Cm; P=IK*Pp*IK.'+K*R*K.'; P=(P+P.')/2;
 end
end
% 1: nominal; 2: planta com ganho +10%% nas colunas de entrada das BCS.
% Filtro sempre utiliza Bd nominal. Nao e uma identificacao de campo.
nomes_cenario={'nominal','ganho_BCS_mais_10pct'};
nomes_filtro={'sem_correcao','Q_0p1','Q_1','Q_10'};
SSE=zeros(2,4,3); pico=zeros(2,4,3); amostras=sum(janela); exemplos=struct();
for r=1:N_real
 rng(1000+r,'twister'); W=Lw*randn(nx,nsim-1); V=bsxfun(@times,sigma_v,randn(ny,nsim));
 for c=1:2
  Bplanta=Bd; if c==2, Bplanta(:,[2 4])=1.1*Bplanta(:,[2 4]); end
  X=zeros(nx,nsim); X(:,1)=0.2; Y=zeros(ny,nsim); Y(:,1)=Cm*X(:,1)+V(:,1);
  Xhat=zeros(nx,nsim,4); Xhat(:,1,:)=-0.2;
  for k=1:nsim-1
   X(:,k+1)=Ad*X(:,k)+Bplanta*U(:,k)+W(:,k);
   Y(:,k+1)=Cm*X(:,k+1)+Dm*U(:,k)+V(:,k+1);
   for f=1:4
    xp=Ad*Xhat(:,k,f)+Bd*U(:,k);
    if f==1, Xhat(:,k+1,f)=xp;
    else, Xhat(:,k+1,f)=xp+Kg(:,:,k+1,f-1)*(Y(:,k+1)-Cm*xp-Dm*U(:,k)); end
   end
  end
  for f=1:4
   erro=X(idx_q,janela)-Xhat(idx_q,janela,f);
   SSE(c,f,:)=reshape(reshape(SSE(c,f,:),3,1)+sum(erro.^2,2),1,1,3);
   pico(c,f,:)=reshape(max(reshape(pico(c,f,:),3,1),max(abs(erro),[],2)),1,1,3);
  end
  if r==1, exemplos(c).X=X; exemplos(c).Xhat=Xhat(:,:,3); exemplos(c).Y=Y; end
 end
end
rmse=sqrt(SSE/(N_real*amostras));
fprintf('Amostragem %.6f s; %d realizacoes pareadas; janela 50--%.1f s.\n',Ts,N_real,T_final);
fprintf('Desvio padrao das medicoes de pressao: %.6g bar.\n',sigma_v(1));
fprintf('Erro de ganho: +10%% nas entradas f_BCS_1 e f_BCS_2 da planta.\n');
labels={}; metodo={}; variavel={}; valores=[]; maximos=[];
for c=1:2
 fprintf('\nCenario: %s\n',nomes_cenario{c});
 for f=1:4
  fprintf('  %s: ',nomes_filtro{f});
  for j=1:3
   fprintf('%s RMSE=%.6g pico=%.6g m3/h; ',n.x{idx_q(j)},rmse(c,f,j),pico(c,f,j));
   labels{end+1,1}=nomes_cenario{c}; metodo{end+1,1}=nomes_filtro{f}; variavel{end+1,1}=n.x{idx_q(j)}; %#ok<SAGROW>
   valores(end+1,1)=rmse(c,f,j); maximos(end+1,1)=pico(c,f,j); %#ok<SAGROW>
  end
  fprintf('\n');
 end
end
saida=fullfile(raiz,'outputs'); if ~isfolder(saida), mkdir(saida); end
resumo=table(labels,metodo,variavel,valores,maximos,'VariableNames',{'cenario','metodo','vazao','RMSE_m3h','pico_abs_m3h'});
writetable(resumo,fullfile(saida,'kalman_metricas.csv'));
save(fullfile(saida,'filtro_kalman.mat'),'Ts','t','idx_med','idx_q','Cm','Dm','Ad','Bd','Obsv','sv_obs','posto_obs','Q','Qc','R','fatores_Q','sigma_v','N_real','nomes_cenario','nomes_filtro','rmse','pico','exemplos','U','janela','-v7');
pasta=fullfile(raiz,'figures','filtro_kalman'); if ~isfolder(pasta), mkdir(pasta); end
fig=figure('Color','w','Position',[40 50 1500 1000]);
for j=1:3
 subplot(3,2,2*j-1); hold on;
 for c=1:2
  if c==1, cor=[0.08 0.41 0.65]; else, cor=[0.83 0.45 0.10]; end
  plot(t,exemplos(c).X(idx_q(j),:),'-','Color',cor,'LineWidth',1.0);
  plot(t,exemplos(c).Xhat(idx_q(j),:),'--','Color',cor,'LineWidth',1.2);
 end
 ylabel(sprintf('%s / m^3/h',n.x{idx_q(j)}),'Interpreter','none'); grid on;
 if j==1, title('Vazoes: desvios simulados e estimados'); legend('Simulado nominal','Estimado nominal','Simulado ganho +10%','Estimado ganho +10%','Location','best'); end
 if j==3, xlabel('Tempo / s'); end
 subplot(3,2,2*j); hold on;
 for c=1:2
  if c==1, cor=[0.08 0.41 0.65]; else, cor=[0.83 0.45 0.10]; end
  plot(t,exemplos(c).X(idx_q(j),:)-exemplos(c).Xhat(idx_q(j),:),'Color',cor);
 end
 yline(0,'k:'); ylabel('Erro / m^3/h'); grid on;
 if j==1, title('Erro = simulado - estimado'); legend('Nominal','Ganho +10%','Location','best'); end
 if j==3, xlabel('Tempo / s'); end
end
ok=salvar_figura(fig,fullfile(pasta,'kalman_vazoes.png'));
pasta_latex=fullfile(fileparts(raiz),'Latex','figuras');
if ok && isfolder(pasta_latex), copyfile(fullfile(pasta,'kalman_vazoes.png'),fullfile(pasta_latex,'kalman_vazoes.png')); end
fprintf('\nFigura da primeira realizacao: figures/filtro_kalman/kalman_vazoes.png\n');
fprintf('Metricas agregadas em outputs/kalman_metricas.csv; dados em filtro_kalman.mat.\n');
