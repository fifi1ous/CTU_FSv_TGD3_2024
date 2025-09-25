clc; clear; format long G
% TG3 ul5 - zadani c.11
% ------------------------------------------------------
%          c.b. HQ/hniv[m] B[° ´ ´´]  L[° ´ ´´]  g[mGal]

Data = [
             42 605.59914 49 54  7.0 12 57 44.8 980924.67
             43  -4.19336 49 54 10.5 12 57 54.3 980925.58
             44 -27.63890 49 54 16.8 12 58  8.5 980931.18
             45  12.17154 49 54 26.5 12 58 11.2 980930.02
             46   6.02125 49 54 31.6 12 58 17.6 980928.97
             47   0.59961 49 54 29.8 12 58 24.4 980927.80
       ];



yo = @(B,PR) 978030 * (1+0.005302 * sin(B*PR)^2 - 0.000007 * sin(B*PR*2)^2);

H = [Data(1,2)];
Vysledky = [];
for i = 1:size(Data,1)-1
    A = Data(i,:);
    B = Data(i+1,:);

    HB_prib = H(i)+ B(2);
    HS = (H(i)+ HB_prib)/2;
    B_A = A(3)+A(4)/60+A(5)/3600;
    B_B = B(3)+B(4)/60+B(5)/3600;
    DB_AB = (B_B - B_A)*3600;
    CyAB = -0.0000254*HS*DB_AB; %[mm]

    yo_A = yo(B_A,pi/180);
    yo_B = yo(B_B,pi/180);
    Dg_FA = A(9)+0.3086*H(i)-yo_A;
    Dg_FB = B(9)+0.3086*HB_prib-yo_B;
    Dg_FAB = (Dg_FA + Dg_FB)/2;
    CDg_AB = 0.0010193 * Dg_FAB * B(2); %[mm]

    DhQ_AB = B(2) + CyAB/1000 + CDg_AB/1000; %[m]

    Vysledky=[Vysledky;DhQ_AB,CyAB,CDg_AB];
    H = [H;H(i)+DhQ_AB];
end

Vysledky = [H(2:end),Vysledky];