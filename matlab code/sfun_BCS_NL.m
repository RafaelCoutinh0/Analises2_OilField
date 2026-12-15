function sfun_BCS_NL(block)
% SFUN_BCS_NL - planta DAE fenomenologica em Simulink (Level-2 MATLAB S-Function).
% Entrada: [f_BCS1; f_BCS2] ABSOLUTAS / Hz (2x1).
% Saida: q_tr ABSOLUTA / m3/h (escalar).
% Estados continuos: x (8x1). Algebraicas: z (4x1), resolvidas em cada RHS.
%
% Atencao: SOMENTE simulacao no modo NORMAL do Simulink com MATLAB e CasADi.
% Nao e destinada a geracao de codigo C nem ao modo rapid accelerator.

setup(block);
end

function setup(block)
block.NumInputPorts  = 1;
block.NumOutputPorts = 1;
block.NumDialogPrms  = 0;
block.SetPreCompPortInfoToDefaults;

block.InputPort(1).Dimensions        = 2;
block.InputPort(1).DatatypeID        = 0;
block.InputPort(1).Complexity        = 'Real';
block.InputPort(1).DirectFeedthrough = false;  % y = x(2), sem u(t) direto
block.OutputPort(1).Dimensions       = 1;
block.OutputPort(1).DatatypeID       = 0;
block.OutputPort(1).Complexity       = 'Real';

block.NumContStates = 8;
block.SampleTimes = [0 0];
block.SimStateCompliance = 'DefaultSimState';

block.RegBlockMethod('Start',@Start);
block.RegBlockMethod('InitializeConditions',@InitializeConditions);
block.RegBlockMethod('Outputs',@Outputs);
block.RegBlockMethod('Derivatives',@Derivatives);
end

function Start(~)
% Construcao unica do avaliador nao linear e do rootfinder.
bcs_nl_rhs('init');
end

function InitializeConditions(block)
block.ContStates.Data = bcs_nl_rhs('xss');
end

function Outputs(block)
% Segundo estado do modelo original = q_tr (absoluta).
block.OutputPort(1).Data = block.ContStates.Data(2);
end

function Derivatives(block)
x = double(block.ContStates.Data(:));
f = double(block.InputPort(1).Data(:));
block.Derivatives.Data = bcs_nl_rhs('rhs',x,f);
end
