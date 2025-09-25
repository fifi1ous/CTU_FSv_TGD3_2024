clc; clear; format long G
% TG3 ul2 - PGU - zadani c.11
% ---------------------------

% hustota prostredi:
Sigma = 2.75; %[g/cm3]
% hustota anomalniho telesa:
sigma = 2.09; %[g/cm3]
% polomer anomalniho telesa (koule/valec):
a = 150; %[m]
% hloubka ulozeni anomalniho telesa:
h = 347; %[m]
% gravitacni konstanta:
G = 6.6726e-11; %[m3/kg/s2]

x=-2000:2000;
SigC=(Sigma-sigma)*1000;

Kon1=1e-5;
Kon2=1e-9;
%% Koule
Mk=SigC*4/3*pi*a^3;
Fk= @(x,h,n) sqrt((x.^2+h.^2).^n);

%vertikální složka gravitačního zrychlení Vz
VzK=G*Mk*h./Fk(x,h,3);

nakresli_graf(1,x,VzK/Kon1,'\textbf{$V_z~[mGal]$}', 'Gradient V_z pro kulový anomální objekt')

%horizonrální složka gradint gravitačního zrychlení Vzx
VzxK=G*Mk*(-3)*x*h./Fk(x,h,5);

nakresli_graf(2,x,VzxK/Kon2,'\textbf{$V_{zx}~[E]$}', 'Gradient V_{zx} pro kulový anomální objekt')

%Vertikální Gradient gravitačního zrychlení Vzz
VzzK=G*Mk*(2*h^2-x.^2)./Fk(x,h,5);

nakresli_graf(3,x,VzzK/Kon2,'\textbf{$V_{zz}~[E]$}', 'Gradient V_{zz} pro kulový anomální objekt')

% Změna vertikálního gradientu zrychlení
VzzzK=G*Mk*3*h*(2*h^2-3*x.^2)./Fk(x,h,7);

nakresli_graf(4,x,VzzzK/Kon2,'\textbf{$V_{zzz}~[\frac{E}{m}]$}', 'Gradient V_{zzz} pro kulový anomální objekt')


%% Nekonečný válec
Mv=SigC*pi*a^2;
Fk= @(x,h,n) (x.^2+h.^2).^n;

%vertikální složka gravitačního zrychlení Vz

VzV=2*G*Mv*h./Fk(x,h,1);

nakresli_graf(5,x,VzV/Kon1,'\textbf{$V_z~[mGal]$}', 'Gradient V_z pro válcový anomální objekt')

%horizonrální složka gradint gravitačního zrychlení Vzx

VzxV=G*Mv*(-4)*x*h./Fk(x,h,2);

nakresli_graf(6,x,VzxV/Kon2,'\textbf{$V_{zx}~[E]$}', 'Gradient V_{zx} pro válcový anomální objekt')

%Vertikální Gradient gravitačního zrychlení Vzz

VzzV=2*G*Mv*(h^2-x.^2)./Fk(x,h,2);

nakresli_graf(7,x,VzzV/Kon2,'\textbf{$V_{zz}~[E]$}', 'Gradient V_{zz} pro válcový anomální objekt')

% Změna vertikálního gradientu zrychlení

VzzzV=G*Mv*4*h*(h^2-3*x.^2)./Fk(x,h,3);

nakresli_graf(8,x,VzzzV/Kon2,'\textbf{$V_{zzz}~[\frac{E}{m}]$}', 'Gradient V_{zzz} pro válcový anomální objekt')
%%
x12=315;

h12=abs(x12)/sqrt(2^(2/3)-1)

x12=335;
h0=abs(x12)*sqrt(3/2)
x12=475;
hm=sqrt(3)*abs(x12)/2

function []= nakresli_graf(n,x,VzK,Ylab,TIT)
    figure(n)
    plot(x,VzK,Color=[96/255,139/255,193/255])
    grid on
    xlabel('X[m]')
    ylabel(Ylab, 'Interpreter', 'latex', 'FontSize', 15, 'FontWeight', 'bold')
    title(TIT)
end