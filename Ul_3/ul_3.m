clc; clear; format long G

%% Parametry Výpočtu
GM = 3986005*10^8;
C20 = -1082.63*10^(-6);
a = 6378137;
w = 7292115*10^(-11);
C40 = 2.37091222*10^(-6);
b = 6356752.3141;
ya = 9.7803267715;
yb = 9.8321863685;
R = 6371000.79;
fi = 0 : 0.5 : 90;

%% Zadání 11
h = 600;

%% Deklarace anonymních funkcí
P20 = @(x) (3/2)*x.^2-1/2;
P40 = @(x) (35/8)*x.^4-(15/4)*x.^2 + 3/8;
q = @(a,w,GM) (a.^3.*w.^2)./GM;
Cl = @(GM,Ro,Fi,a,C20,w) GM/Ro.*(1+(a./Ro).^2.*C20.*P20(sind(Fi))+(1/3).*q(a,w,GM).*(a./Ro).^(-3).*(1-P20(sind(Fi))));
Hel = @(GM,Ro,Fi,a,C20,C40,w) GM/Ro.*(1+(a./Ro).^2.*C20.*P20(sind(Fi))+(a./Ro).^4.*C40.*P40(sind(Fi))+(1/3).*q(a,w,GM).*(a./Ro).^(-3).*(1-P20(sind(Fi))));

%% 1a Tvar 0 nad rovníkem
% Clairotův sféroid
U0_c1 = Cl(GM,a,0,a,C20,w);
Ro0_c1 = a;
Ro0_cD1 = 0;
while max(abs(Ro0_c1-Ro0_cD1))>0.000001
    Ro0_cD1 = Ro0_c1;
    Ro0_c1 = GM/U0_c1 .* (1 + (a./Ro0_c1).^2.*C20.*P20(sind(fi))+(1/3).*q(a,w,GM).*(a./Ro0_c1).^(-3).*(1-P20(sind(fi))));
end

% Helmertův sféroid
U0_Hl1 = Hel(GM,a,0,a,C20,C40,w);
Ro0_Hl1 = a;
Ro0_HlD1 = 0;
while max(abs(Ro0_Hl1-Ro0_HlD1))>0.000001
    Ro0_HlD1 = Ro0_Hl1;
    Ro0_Hl1 = GM/U0_Hl1 .* (1 + (a./Ro0_Hl1).^2.*C20.*P20(sind(fi))+(a./Ro0_Hl1).^4.*C40.*P40(sind(fi))+(1/3).*q(a,w,GM).*(a./Ro0_Hl1).^(-3).*(1-P20(sind(fi))));
end

%% 1b Tvar H nad rovníkem
% Clairotův sféroid
U0_c2 = Cl(GM,a+h,0,a,C20,w);
Ro0_c2 = a+h;
Ro0_cD2 = 0;
while max(abs(Ro0_c2-Ro0_cD2))>0.000001
    Ro0_cD2 = Ro0_c2;
    Ro0_c2 = GM/U0_c2 .* (1 + (a./Ro0_c2).^2.*C20.*P20(sind(fi))+(1/3).*q(a,w,GM).*(a./Ro0_c2).^(-3).*(1-P20(sind(fi))));
end

% Helmertův sféroid
U0_Hl2 = Hel(GM,a+h,0,a,C20,C40,w);
Ro0_Hl2 = a+h;
Ro0_HlD2 = 0;
while max(abs(Ro0_Hl2-Ro0_HlD2))>0.000001
    Ro0_HlD2 = Ro0_Hl2;
    Ro0_Hl2 = GM/U0_Hl2 .* (1 + (a./Ro0_Hl2).^2.*C20.*P20(sind(fi))+(a./Ro0_Hl2).^4.*C40.*P40(sind(fi))+(1/3).*q(a,w,GM).*(a./Ro0_Hl2).^(-3).*(1-P20(sind(fi))));
end
%% 1c 
k = @(a,Ro,C20,w,GM) (a./Ro).^2*C20-1/3*q(a,w,GM).*(a./Ro).^(-3);
GradCL = (GM/U0_c2 * k(a,Ro0_c2,C20,w,GM)-...
          GM/U0_c1 * k(a,Ro0_c1,C20,w,GM)) .* 3/2 .* sind(2*fi);
GradCL = GradCL * (pi/180);

k1 = @(a,Ro,C,n) (a./Ro).^n.*C;
M = @(a,Ro,w,GM) 1/3 * q(a,w,GM) * (a./Ro).^(-3);
GradHel = (GM/U0_c2*(k1(a,Ro0_Hl2,C20,2) - M(a,Ro0_Hl2,w,GM)) - GM/U0_c1*(k1(a,Ro0_Hl1,C20,2) - M(a,Ro0_Hl1,w,GM))).*3/2.*sind(2*fi) +...
          (GM/U0_c2 * k1(a,Ro0_Hl2,C40,4)-GM/U0_c1 * k1(a,Ro0_Hl1,C40,4)).*(5/8*sind(2*fi)-35/16 * sind(4*fi));
GradHel = GradHel * (pi/180);
%% 1d
e2 = (a^2 - b^2)/a^2;
B = atand(a^2/b^2 * tand(fi));
N = a./sqrt(1-e2*sind(B).^2);
xel = N .* cosd(B);
zel = N * (1-e2).*sind(B);
Roel = sqrt(xel.^2 + zel.^2);

%% 2
% a
gam_C = GM ./ (Ro0_c1).^2 + 3*GM * a^2./Ro0_c1.^4 * C20 .* P20(sind(fi)) - GM * 2/3 * q(a,w,GM) * (Ro0_c1)/a^3 .* (1-P20(sind(fi)));

% b
gam_H = GM ./ ((Ro0_Hl1).^2) .* (1 + 3 * (a./Ro0_Hl1).^2 * C20 .* P20(sind(fi)) + 5 * (a./Ro0_Hl1).^4 * C40 .* P40(sind(fi)) - 2/3 .* q(a,w,GM) .* (a./Ro0_Hl1).^(-3) .* (1-P20(sind(fi))));

% c
gam_E = (a*ya * cosd(B).^2+b*yb*sind(B).^2)./sqrt(a^2 * cosd(B).^2 + b^2*sind(B).^2);

% d
gam_K = GM/R^2 + R*w^2*(1-5/2*cosd(fi).^2);
%% Vykreslení výsledků

%a
PlotGraph(1,fi,[Ro0_c1;Ro0_c2]/1000,'Průběh hladionových ploch pro Clairautův sféroid','\phi', '\rho [km]',{"výška h = 0 m","výška h = " + string(h) + " m" },{'k','r'},[0,10,20,30,40,50,60,70,80,90],{'0°','10°','20°','30°','40°','50°','60°','70°','80°','90°'})
PlotGraph(2,fi,[Ro0_Hl1;Ro0_Hl2]/1000,'Průběh hladionových ploch pro Helmertův sféroid','\phi', '\rho [km]',{"výška h = 0 m","výška h = " + string(h) + " m" },{'k','r'},[0,10,20,30,40,50,60,70,80,90],{'0°','10°','20°','30°','40°','50°','60°','70°','80°','90°'})

%b
PlotGraph(3,fi,(Ro0_c2 - Ro0_c1),'Sbíhavost hladinových ploch pro Clairautův sféroidu','\phi', 'Rozdíl vzdáleností \Delta \rho [m]',{"Sbíhavost hladinových ploch"},{'b'},[0,10,20,30,40,50,60,70,80,90],{'0°','10°','20°','30°','40°','50°','60°','70°','80°','90°'})
PlotGraph(4,fi,(Ro0_Hl2 - Ro0_Hl1),'Sbíhavost hladinových pro Helmertův sféroid','\phi', 'Rozdíl vzdáleností \Delta \rho [m]',{"Sbíhavost hladinových ploch"},{'b'},[0,10,20,30,40,50,60,70,80,90],{'0°','10°','20°','30°','40°','50°','60°','70°','80°','90°'})

%c
PlotGraph(5,fi,GradCL,'Gradient sbíhavosti hladinových ploch pro Clairautův sféroid','\phi', 'Gradient sbíhavosti [m/°]',{"Gradient sbíhavosti hladinových ploch"},{'k'},[0,10,20,30,40,50,60,70,80,90],{'0°','10°','20°','30°','40°','50°','60°','70°','80°','90°'})
PlotGraph(6,fi,GradHel,'Gradient sbíhavosti hladinových ploch pro Helmertův sféroid','\phi', 'Gradient sbíhavosti [m/°]',{"Gradient sbíhavosti hladinových ploch"},{'k'},[0,10,20,30,40,50,60,70,80,90],{'0°','10°','20°','30°','40°','50°','60°','70°','80°','90°'})


%d
PlotGraph(7,fi,[(Ro0_c1 - Roel);(Ro0_Hl1 - Roel)*100],'Rozdíl geocentrických průvodičů s daným hladinovým elipsoidem GRS80','\phi', '\rho',{"Clairotův sféroid [m]","Helmertův sféroid [cm]"},{'r','b'},[0,10,20,30,40,50,60,70,80,90],{'0°','10°','20°','30°','40°','50°','60°','70°','80°','90°'})

PlotGraph(8,fi,gam_C,'Průběh normálního tíhové zrychlení na povrchu Clairautův sféroid','\phi', 'tíhové zrychlení \gamma [m/s^2]',{"Normálního tíhové zrychlení Clairotův sféroid"},{'k'},[0,10,20,30,40,50,60,70,80,90],{'0°','10°','20°','30°','40°','50°','60°','70°','80°','90°'})
PlotGraph(9,fi,gam_H,'Průběh normálního tíhové zrychlení na povrchu Helmertův sféroid','\phi', 'tíhové zrychlení \gamma [m/s^2]',{"Normálního tíhové zrychlení Helmertův sféroid"},{'k'},[0,10,20,30,40,50,60,70,80,90],{'0°','10°','20°','30°','40°','50°','60°','70°','80°','90°'})
PlotGraph(10,fi,gam_E,'Průběh normálního tíhové zrychlení na povrchu hladionového elipsoidu','\phi', 'tíhové zrychlení \gamma [m/s^2]',{"Normálního tíhové zrychlení hladinového elipsoidu"},{'k'},[0,10,20,30,40,50,60,70,80,90],{'0°','10°','20°','30°','40°','50°','60°','70°','80°','90°'})
PlotGraph(11,fi,gam_K,'Průběh normálního tíhové zrychlení na povrchu hladinové koule','\phi', 'tíhové zrychlení \gamma [m/s^2]',{"Normálního tíhové zrychlení hladinové koule"},{'k'},[0,10,20,30,40,50,60,70,80,90],{'0°','10°','20°','30°','40°','50°','60°','70°','80°','90°'})

%%
N=[Ro0_c1',Ro0_c2',(Ro0_c1 - Roel)',Ro0_Hl1',Ro0_Hl2',(Ro0_Hl1 - Roel)'*100];
N = round(N,4);
Text = ["\phi [°]",...
        "1)Délka průvodiče ve výšce 0[m]",...
        "1)Délka průvodiče ve výšce h[m]",...
        "1)Rozdíl geocentrických průvodičů [cm]",...
        "2)Délka průvodiče ve výšce 0[m]",...
        "2)Délka průvodiče ve výšce h[m]",...
        "2)Rozdíl geocentrických průvodičů [cm]"];
[T1,X1] = GenerateTable(fi,N,10,Text);

N=[GradCL',(Ro0_c2 - Ro0_c1)',GradHel',(Ro0_Hl2 - Ro0_Hl1)'];
N = round(N,4);
Text = ["\phi [°]",...
        "1)Sbíhavost hladinových ploch [m]",...
        "1)Gradient sbíhavosti hladinových ploch [m/°]",...
        "2)Sbíhavost hladinových ploch [m]",...
        "2)Gradient sbíhavosti hladinových ploch [m/°]"];
[T2,X2] = GenerateTable(fi,N,5,Text);

N=[gam_C',gam_H',gam_E',gam_K'];
N = round(N,6);
Text = ["\phi [°]",...
        "1)Normální tíhové zrychlení na povrchu [m/s^2]",...
        "2)Normální tíhové zrychlení na povrchu [m/s^2]",...
        "3)Normální tíhové zrychlení na povrchu [m/s^2]",...
        "4)Normální tíhové zrychlení na povrchu [m/s^2]"];
[T3,X3] = GenerateTable(fi,N,10,Text);


%% Grafová funkce
function [] = PlotGraph(id,Fi,Ro,nadpis,xpopis, ypopis,legenda,colour,specialX,specialXLabels)
    r = length(colour);

    figure(id)
    for n = 1:r
        plot(Fi,Ro(n,:),'Color',colour{n})
        hold on
    end
    title(nadpis);
    xlabel(xpopis);
    ylabel(ypopis);
    legend(legenda,'Location','best');
    xticks(specialX);
    xticklabels(specialXLabels);
    grid on
    hold off
end

%Tabulky s vásledky
function [T,X] = GenerateTable(fi,X,int,Text)
    Fi = 0:int:90;
    INT = [];
    for i = 1 : length (Fi)
        INT = [INT;find(fi == Fi(i))];
    end
    X = X(INT,:);
    X = [Fi',X];
    T = array2table(X,"VariableNames",Text);
end