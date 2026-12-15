%% 5. DISCRETIZACAO: EULER EXPLICITO E ZOH
% O passo interno h do integrador e DIFERENTE do periodo de amostragem Ts.
% Ts=0.1 s e um EXEMPLO para comparacao, nao uma especificacao de hardware.
clearvars; close all;
raiz=configurar_projeto(); arquivo=fullfile(raiz,'outputs','modelo_linear.mat');
if ~isfile(arquivo), error('Execute antes etapa_2_linearizacao.m.'); end
s=load(arquivo,'lin'); lin=s.lin; n=lin.nomes;
A=lin.A; B=lin.B; C=lin.C; D=lin.D; nx=size(A,1); nu=size(B,2);
% Ajuste esta escolha didatica apos definir sensores, atuadores e desempenho.
Ts_controle=0.1; Ts=Ts_controle;
if ~isscalar(Ts) || ~isfinite(Ts) || Ts<=0, error('BCS:Ts','Ts deve ser positivo.'); end
lambda=eig(A);
if any(real(lambda)>=-1e-10)
    error('BCS:Euler','O calculo automatico requer polos estaveis; reveja o modelo.');
end
tau_rapida=1/max(abs(lambda));
h_limite=min(-2*real(lambda)./(abs(lambda).^2));
% Precisao ilustrativa: h <= 2% da menor escala modal, alem da estabilidade.
h_max=min(0.02*tau_rapida,0.8*h_limite);
N_sub=max(1,ceil(Ts/h_max)); h_euler=Ts/N_sub;
Ah=eye(nx)+h_euler*A; Bh=h_euler*B;
% M subpassos de Euler sob entrada ZOH: modelo equivalente a cada Ts.
Fh=[Ah Bh;zeros(nu,nx) eye(nu)]; Fs=Fh^N_sub;
Ad_euler=Fs(1:nx,1:nx); Bd_euler=Fs(1:nx,nx+1:end);
Cd_euler=C; Dd_euler=D;
sys_zoh=c2d(ss(A,B,C,D),Ts,'zoh');
Ad_zoh=sys_zoh.A; Bd_zoh=sys_zoh.B; Cd_zoh=sys_zoh.C; Dd_zoh=sys_zoh.D;
j=2; u=zeros(nu,1); u(j)=1; T_final=240;
N=ceil(T_final/Ts); td=(0:N)*Ts;
Xe=zeros(nx,N+1); Xz=zeros(nx,N+1);
for k=1:N
    Xe(:,k+1)=Ad_euler*Xe(:,k)+Bd_euler*u;
    Xz(:,k+1)=Ad_zoh*Xz(:,k)+Bd_zoh*u;
end
% Solucao continua exata sob entrada constante em uma malha 4 vezes mais densa.
tc=(0:4*N)*Ts/4; Nc=numel(tc); E=expm([A B;zeros(nu,nx+nu)]*(Ts/4));
Ac=E(1:nx,1:nx); Bc=E(1:nx,nx+1:end); Xc=zeros(nx,Nc);
for k=1:Nc-1, Xc(:,k+1)=Ac*Xc(:,k)+Bc*u; end
Yc9=[Xc+lin.x_ss;lin.z_ss(1)+lin.Zx(1,:)*Xc+lin.Zu(1,:)*u];
Ye9=[Xe+lin.x_ss;lin.z_ss(1)+lin.Zx(1,:)*Xe+lin.Zu(1,:)*u];
Yz9=[Xz+lin.x_ss;lin.z_ss(1)+lin.Zx(1,:)*Xz+lin.Zu(1,:)*u];
% Zoom em que todas as amostras internas do Euler sao realmente simuladas.
nf=ceil(1.5*Ts/h_euler); tf=(0:nf)*h_euler;
Efast=expm([A B;zeros(nu,nx+nu)]*h_euler);
Az=Efast(1:nx,1:nx); Bz=Efast(1:nx,nx+1:end);
Xef=zeros(nx,nf+1); Xzf=zeros(nx,nf+1);
for k=1:nf
    Xef(:,k+1)=Ah*Xef(:,k)+Bh*u;
    Xzf(:,k+1)=Az*Xzf(:,k)+Bz*u;
end
err_fast=max(abs(Xef(5,:)-Xzf(5,:)));
err_fast_pct=100*err_fast/max(max(abs(Xzf(5,:))),eps);
err_sample_max=max(abs(Xe(:)-Xz(:)));
fprintf('\n=== ETAPA 5: EULER COM SUBPASSOS E ZOH ===\n');
fprintf('Ts de controle (exemplo) = %.9f s\n',Ts);
fprintf('Passo interno Euler h = %.12f s; subpassos = %d\n',h_euler,N_sub);
fprintf('Menor escala modal aproximada = %.9f s\n',tau_rapida);
if Ts>tau_rapida
    warning('BCS:AmostragemRapida', ...
        ['Ts excede a escala do modo mais rapido; o ZOH continua exato ', ...
         'nas amostras, mas o transitorio nao e resolvido pelas medicoes.']);
end
fprintf('Limite de estabilidade de Euler h < %.12f s\n',h_limite);
fprintf('Erro maximo no zoom q_mean_1 = %.6g m3/h (%.4f%% da variacao maxima)\n',err_fast,err_fast_pct);
fprintf('Erro maximo em amostras dos estados = %.6g (unidades mistas)\n',err_sample_max);
if max(abs(eig(Ah)))>=1, error('BCS:Euler','Euler instavel no passo interno.'); end
Xd={Xe,Xz};
save(fullfile(raiz,'outputs','discretizacao.mat'),'Ts','Ts_controle','h_euler','N_sub', ...
    'h_limite','tau_rapida','T_final','Ad_euler','Bd_euler','Cd_euler','Dd_euler', ...
    'Ad_zoh','Bd_zoh','Cd_zoh','Dd_zoh','j','u','td','Xd','tf','Xef','Xzf', ...
    'err_fast','err_fast_pct','err_sample_max');
pasta=fullfile(raiz,'figures','discretizacao'); if ~isfolder(pasta), mkdir(pasta); end
ids=[1 3 6;2 5 8;4 7 9]; rotulos={n.x_labels{:},n.z_labels{1}};
unidades={n.x_units{:},n.z_units{1}};
fig=figure('Color','w','Position',[40 50 1650 970]);
for a=1:3
    for b=1:3
        idx=ids(a,b); subplot(3,3,3*(a-1)+b); hold on;
        plot(tc,Yc9(idx,:),'LineWidth',1.5);
        plot(td,Ye9(idx,:),'--','LineWidth',1.1);
        plot(td,Yz9(idx,:),':','LineWidth',1.4);
        title(rotulos{idx}); xlabel('Tempo / s');
        ylabel(sprintf('%s / %s',rotulos{idx},unidades{idx})); grid on;
        if a==1 && b==1, legend('Continuo','Euler com subpassos','ZOH','Location','best'); end
    end
end
ok1=salvar_figura(fig,fullfile(pasta,'discretizacao-f_BCS_1.png'));
fig=figure('Color','w','Position',[70 70 1050 520]);
plot(tf,Xzf(5,:),'k-','LineWidth',1.6); hold on;
plot(tf,Xef(5,:),'--','LineWidth',1.4);
marks=1:N_sub:(nf+1); plot(tf(marks),Xzf(5,marks),'ko','MarkerSize',5);
xlabel('Tempo / s'); ylabel('Desvio q_{mean,1} / (m^3/h)');
title('Transitorio rapido: degrau de +1 Hz em f_{BCS,1}'); grid on;
legend('Continuo / ZOH interno','Euler em h','Amostras a cada Ts','Location','best');
ok2=salvar_figura(fig,fullfile(pasta,'discretizacao_transitorio_rapido.png'));
pl=fullfile(fileparts(raiz),'Latex','figuras');
if isfolder(pl)
    if ok1, copyfile(fullfile(pasta,'discretizacao-f_BCS_1.png'),fullfile(pl,'discretizacao.png')); end
    if ok2, copyfile(fullfile(pasta,'discretizacao_transitorio_rapido.png'),fullfile(pl,'discretizacao_transitorio_rapido.png')); end
end
