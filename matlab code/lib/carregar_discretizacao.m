function [Ts,Ad,Bd,Cd,Dd] = carregar_discretizacao(raiz,lin)
% Reutiliza e valida o modelo ZOH calculado na etapa 5.
arquivo=fullfile(raiz,'outputs','discretizacao.mat');
if ~isfile(arquivo)
    error('BCS:DiscretizacaoAusente','Execute antes etapa_5_discretizacao.');
end
s=load(arquivo,'Ts','Ad_zoh','Bd_zoh','Cd_zoh','Dd_zoh');
campos={'Ts','Ad_zoh','Bd_zoh','Cd_zoh','Dd_zoh'};
for k=1:numel(campos)
    if ~isfield(s,campos{k})
        error('BCS:DiscretizacaoIncompleta','Execute novamente etapa_5_discretizacao.');
    end
end
Ts=s.Ts;
if ~isscalar(Ts) || ~isfinite(Ts) || Ts<=0
    error('BCS:TsInvalido','Ts invalido. Execute novamente etapa_5_discretizacao.');
end
sys=c2d(ss(lin.A,lin.B,lin.C,lin.D),Ts,'zoh');
salvas={s.Ad_zoh,s.Bd_zoh,s.Cd_zoh,s.Dd_zoh};
atuais={sys.A,sys.B,sys.C,sys.D};
for k=1:numel(salvas)
    if ~isequal(size(salvas{k}),size(atuais{k})) || any(~isfinite(salvas{k}(:)))
        error('BCS:DiscretizacaoDesatualizada','Execute novamente etapa_5_discretizacao.');
    end
    if norm(salvas{k}-atuais{k},inf)>1e-9*max(1,norm(atuais{k},inf))
        error('BCS:DiscretizacaoDesatualizada', ...
            'Modelo linear alterado. Execute novamente etapa_5_discretizacao.');
    end
end
Ad=s.Ad_zoh; Bd=s.Bd_zoh; Cd=s.Cd_zoh; Dd=s.Dd_zoh;
fprintf('Ts de controle da etapa 5 = %.12f s\n',Ts);
end
