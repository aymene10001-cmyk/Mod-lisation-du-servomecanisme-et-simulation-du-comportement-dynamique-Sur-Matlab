# Mod-lisation-du-servomecanisme-et-simulation-du-comportement-dynamique-Sur-Matlab
%% TPMCC.m - UE 422 Automatique Appliquee M1 IST
%  TP1 : modelisation du servomecanisme (Q1 a Q4)
clear; clc; close all;

%% Q1 - Parametres du moteur CC et des capteurs (unites MKS)
R   = 1.34;                  % [Ohm]
L   = 0.12e-3;               % [H]
Ke  = 60/(585*2*pi);         % [V s rad^-1]
Kc  = 16.3e-3;               % [N m A^-1]
Jm  = 9.19e-7;               % [kg m^2]
Kom = (1.75e-3)/(2*pi/60);   % [V s rad^-1]   (K_Omega)
Kth = 0.5/(10*pi/180);       % [V rad^-1]     (K_Theta)
x   = 36;                    % rapport de reduction

% Valeurs par defaut
f   = 1e-6;                  % [N m s rad^-1]
Rc  = 0;                     % [Ohm]
Cr0 = 1e-3;                  % [N m]
U0  = 10;                    % [V]

%% Fonctions de transfert generales (2.13) et (2.14)
s      = tf('s');
den    = @(f,Rc) (R+L*s)*(R+Rc+L*s)*(2*Jm*s+(1+1/x^2)*f) + Kc*Ke*((R+L*s)+(R+Rc+L*s));
TUUGT  = @(f,Rc)  Kc*Kom*(R+Rc+L*s) / den(f,Rc);          % [V/V]
TPrUGT = @(f,Rc) -Kom*(R+L*s)*(R+Rc+L*s) / den(f,Rc);     % [V/(N m)]

w = logspace(0,5,2000);      % [rad/s]

% Cas a) : Rc = 0, f varie de +-100 %
va  = [0 1e-6 2e-6];
lga = {'f = 0','f = 10^{-6}','f = 2.10^{-6}'};
% Cas b) : f nominal, Rc varie de 0 a "tres grand" (1e6 Ohm ~ infini)
vb  = [0 1 5 20 1e6];
lgb = {'R_c = 0','R_c = 1 \Omega','R_c = 5 \Omega','R_c = 20 \Omega','R_c = 10^6 \Omega'};

%% Q2 - Bode de TUUGT, cas a) et b)
tracerBode(@(v) TUUGT(v,0),    va, lga, 'Q2 a) Bode TUUGT - f variable',  w);
tracerBode(@(v) TUUGT(1e-6,v), vb, lgb, 'Q2 b) Bode TUUGT - Rc variable', w);

%% Q3 - Bode de TPrUGT, cas a) et b)
tracerBode(@(v) TPrUGT(v,0),    va, lga, 'Q3 a) Bode TPrUGT - f variable',  w);
tracerBode(@(v) TPrUGT(1e-6,v), vb, lgb, 'Q3 b) Bode TPrUGT - Rc variable', w);

%% Fonction locale (doit rester a la fin du fichier)
function tracerBode(G, valeurs, etiquettes, titre, w)
    sys = cell(1,numel(valeurs));
    for k = 1:numel(valeurs)
        sys{k} = G(valeurs(k));
    end
    figure('Name',titre);
    bode(sys{:}, w); grid on;
    legend(etiquettes,'Location','southwest');
end
