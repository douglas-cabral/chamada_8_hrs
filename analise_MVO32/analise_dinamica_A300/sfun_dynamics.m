function [sys,X0,str,ts,simStateCompliance] = sfun_dynamics(t,X,U,flag,i_cond,X0)
% Autor: Antônio B. Guimarães Neto, 2021-11-11
% 
% Template geral da S-Function pode ser obtido no Simulink:
%   - Digite simulink na command window
%   Na janela Simulink Library Browser, clique na sequência:
% 
%   - User-defined functions
%       |
%       -> S-Function Examples
%           |
%           -> MATLAB file S-functions
%               |
%               -> Level-1 MATLAB S-functions
% 
% Esta S-Function foi adaptada do template para uso com a função dinâmica
% "dynamics.m" desenvolvida no curso de MVO-32 em 2021

switch flag
    
    % Initialization
    case 0
        [sys,X0,str,ts,simStateCompliance] = mdlInitializeSizes(X0);

    % Derivatives
    case 1
        sys = dynamics(t,X,U,i_cond);

    % Nothing
    case {2,4,9}
        sys = [];

    % Outputs
    case 3
        [~,Y] = dynamics(t,X,U,i_cond);
        sys = [X
            Y];

    % Unexpected flags
    otherwise
        DAStudio.error('Simulink:blocks:unhandledFlag',num2str(flag));

end

% end sfuntmpl

function [sys,X0,str,ts,simStateCompliance] = mdlInitializeSizes(X0)

sizes = simsizes;

sizes.NumContStates = 12;
sizes.NumDiscStates = 0;
sizes.NumOutputs = 12+9;
sizes.NumInputs = 5;
sizes.DirFeedthrough = 1;
sizes.NumSampleTimes = 1;

sys = simsizes(sizes);

% initialize the initial conditions

% str is always an empty matrix
str = [];

% initialize the array of sample times
ts = [0 0];

simStateCompliance = 'UnknownSimState';

% end mdlInitializeSizes