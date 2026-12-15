COMPARAR CONTROLE PI (FTs) E PLANTA NAO LINEAR DAE NO SIMULINK
================================================================

ARQUIVOS
- sfun_BCS_NL.m                 bloco S-function continuo de 8 estados
- bcs_nl_rhs.m                 equacoes do seu sym_dynamics + solucao de g=0 por CasADi
- adicionar_NL_ao_Simulink.m   cria novo .slx com duas plantas e Scope de 3 curvas
- comparar_por_replay_FT_NL.m  alternativa sem S-function: simular_dae e From Workspace

ANTES DE COMECAR
1) Copie todos os .m para a PASTA PRINCIPAL DO PROJETO, no path do MATLAB.
2) Mantenha disponiveis: configurar_projeto.m, sym_dynamics.m,
   simular_dae.m, Pipe.m, Well.m, Choke.m, Manifold.m, Pump.m,
   CasADi e as demais dependencias originais.
3) Execute gerar_simulink_PI_FTs_BCS.m pelo menos uma vez para gerar
   controle_PI_FTs_BCS.slx.
4) Certifique-se de que outputs/modelo_linear.mat existe.

OPCAO A - PLANTA NL REAL EM SIMULINK (PREFERIDA)
------------------------------------------------
% No MATLAB:
adicionar_NL_ao_Simulink('NL');
% Rode a simulacao com Run no modelo aberto.

Isso cria controle_PI_FTs_e_NL.slx sem alterar o original.
Scope_qtr exibe, nesta ordem: referencia, qtr da FT, qtr da planta NL.
As mesmas frequencias absolutas f1,f2 dirigem as duas plantas.
O PI usa qtr da PLANTA NL para realimentar: teste de controle real sobre NL.
O modelo FT e executado em paralelo, sem afetar o PI.

Para comparar apenas os dois modelos sob o PI sintonizado pela FT:
adicionar_NL_ao_Simulink('FT');
% Atenção: o comando sobrescreve a copia controle_PI_FTs_e_NL.slx;
% o modelo original controle_PI_FTs_BCS.slx permanece preservado.

Se desejar limpar o cache do modelo DAE: bcs_nl_rhs('reset');

OPCAO B - PLANTA NL SIMULADA FORA, CURVA NO MESMO SCOPE
------------------------------------------------------
% Com o mesmo base workspace com Kp, Ki etc preparados:
comparar_por_replay_FT_NL

Gera controle_PI_replay_NL.slx, sem modificar o modelo original.
O resultado NL usa simular_dae(mdl,t,U), com as MESMAS frequencias do PI.
Entao importa qtr_NL por From Workspace e adiciona a terceira curva ao Scope.
E um teste de reproduzir a entrada (open-loop replay), nao uma malha NL.

A PLANTA NAO LINEAR
-------------------
No projeto, o vetor de entradas completas e
u = [f_BP; p_topside; f_BCS1; alpha1; f_BCS2; alpha2].
O bloco recebe APENAS [f_BCS1; f_BCS2], em Hz ABSOLUTOS.
As demais entradas usam o valor do ponto estacionario, mdl.u0.
A saida e x(2), vazao total q_tr, em m3/h ABSOLUTOS.
As 8 EDOs sao integradas pelo solver Simulink (ode15s).
As quatro restricoes alg. sao resolvidas por CasADi rootfinder Newton.

IMPORTANTE
----------
Nao coloque `simular_dae(mdl,t,U)` diretamente em um MATLAB Function Block:
essa rotina faz uma simulacao inteira e nao e um bloco de dinamica em passo.
O metodo S-function foi preparado mas nao testado no MATLAB/Simulink
neste ambiente. Se a resolucao algebrica falhar perto dos limites,
reduza o degrau de referencia e confira consistencia das condicoes iniciais.
A solucao do sistema DAE por rootfinder a cada avaliacao pode ser custosa.

Se o codigo nao encontrar CasADi, corrija o caminho addpath dentro de
sym_dynamics.m para o caminho da instalacao do seu PC.
