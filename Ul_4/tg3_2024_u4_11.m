clc; clear; format long G
% TG3 ul4 - zadani c.11
% ---------------------

% astronomicke souradnice vypocetnich bodu
%          fi       lambda
%      [ °  ´ ´´] [ °  ´ ´´]
body = [
        49 55  0   16  0  0   % vypocetni bod X1
        49 55  0   16 10  0   % vypocetni bod X2
        49 55  0   16 20  0   % vypocetni bod X3
        49 45  0   16  0  0   % vypocetni bod X4
        49 45  0   16 10  0   % vypocetni bod X5
        49 45  0   16 20  0   % vypocetni bod X6
        49 35  0   16  0  0   % vypocetni bod X7
        49 35  0   16 10  0   % vypocetni bod X8
        49 35  0   16 20  0   % vypocetni bod X9
       ];

body = [
        49 35  0   16 20  0    
        49 35  0   16 30  0    
        49 35  0   16 40  0    
        49 25  0   16 20  0    
        49 25  0   16 30  0    
        49 25  0   16 40  0    
        49 15  0   16 20  0 
        49 15  0   16 30  0    
        49 15  0   16 40  0 
       ];

% polomer nahradni koule
R = 6371000.79; %[m]

[gridEGM,metadata] = datareader.read_EGM96('EGM96360.DAT');
Tihove_body = datareader.read_tihove_body('TIHBODY.ASC');

Tihove_body = [Tihove_body(:,1)+Tihove_body(:,2)/60+Tihove_body(:,3)/3600,Tihove_body(:,4)+Tihove_body(:,5)/60+Tihove_body(:,6)/3600,Tihove_body(:,7:8)];

FI = gridEGM(:,1) + gridEGM(:,6)/3600;
LAM = gridEGM(:,2) + gridEGM(:,7)/3600./cosd(FI);
EGM_as = [FI,LAM];

Body = [body(:,1)+body(:,2)/60+body(:,3)/3600,body(:,4)+body(:,5)/60+body(:,6)/3600];

%% 0.1 clip
buffer = 1.5;
min_B = min(Body(:,1)) - buffer; max_B = max(Body(:,1)) + buffer;
min_L = min(Body(:,2)) - buffer; max_L = max(Body(:,2)) + buffer;

IND_EGM = find(EGM_as(:,1) > min_B & EGM_as(:,1) < max_B & EGM_as(:,2) > min_L & EGM_as(:,2) < max_L);
IND_TIH = find(Tihove_body(:,1) > min_B & Tihove_body(:,1) < max_B & Tihove_body(:,2) > min_L & Tihove_body(:,2) < max_L);

EGM = [EGM_as(IND_EGM,:),gridEGM(IND_EGM,3:end)];
TIH = Tihove_body(IND_TIH,:);

%% Vyzobání dat
Ba_EGM = EGM(:,1);
La_EGM = EGM(:,2);
N_EGM = EGM(:,3);
dqp_EGM = EGM(:,4);
dgs_EGM = EGM(:,5);
e_EGM = EGM(:,6);
n_EGM = EGM(:,7);

B_tih = TIH(:,1);
L_tih = TIH(:,2);
H_tih = TIH(:,3);
g_tih = TIH(:,4);
%% 0.2 Dopočítání dat
Body_A = [];
for n = 1 : size(Body,1)
    b = Body(n,:);
    [Rec] = interpolation.grid(b,Ba_EGM,La_EGM);
    Rec = [Rec,e_EGM(Rec(:,3))/3600,n_EGM(Rec(:,3))/3600,N_EGM(Rec(:,3)),dgs_EGM(Rec(:,3))];


    % interpolation.plot_rec(Rec,b,Ba_EGM,La_EGM,n)

    Bod = interpolation.inter(Rec,b);
    Body_A = [Body_A;Bod];
end

Body = [Body_A(:,1) - Body_A(:,3), Body_A(:,2) - Body_A(:,4) ./ cosd(Body_A(:,1))];
%% Převedení na elipsoidické
B_EGM = Ba_EGM - e_EGM/3600;
L_EGM = La_EGM - n_EGM/3600./cosd(Ba_EGM);
%% 1.0 redukce měřené tíže
a = 6378137;
b = 6356752.3141;
ya = 9.7803267715;
yb = 9.8321863685;

ygrs80 = (a * ya * cosd(B_tih).^2 +  b * yb * sind(B_tih).^2) ./ sqrt(a^2 * cosd(B_tih).^2 + b^2 * sind(B_tih).^2);

Gp1 = g_tih -14 + 0.3086 * H_tih;

d_gf = Gp1 - ygrs80/10^(-5);
%% 2.0 Navrzžení integrační sítě
dB = 10;
dL = 15;
grid = {};
for n = 1:size(Body,1)
    M = [];
    Bod = Body(n,:);
    x_vector = Bod(1)-1:dB/60:Bod(1)+1;
    y_vector = Bod(2)-1:dL/60:Bod(2)+1;
    for m = 1:length(x_vector)
        for j = 1:length(y_vector)
            M = [M;x_vector(m),y_vector(j)];
        end
    end
    grid = [grid, M];
end

%% 3.0
% lat = unique(grid{1}(:,1)); % Unique latitudes
% lon = unique(grid{1}(:,2)); % Unique longitudes
% 
% % Grid size
% numRows = length(lat);
% numCols = length(lon);
% 
% % Initialize a cell array to hold the corners of each rectangle
% rectangles = {};
% 
% % Loop through the grid to extract rectangle corners
% for i = 1:numRows-1
%     for j = 1:numCols-1
%         % Extract the four corners
%         corners = [
%             lat(i), lon(j);       % Top-left
%             lat(i), lon(j+1);     % Top-right
%             lat(i+1), lon(j+1);   % Bottom-right
%             lat(i+1), lon(j)      % Bottom-left
%         ];
% 
%         % Store in cell array
%         rectangles = [rectangles; {corners}, mean(corners(:,1)), mean(corners(:,2))];
%     end
% end
% 
% inTih = {};
% inEGM = {};
% for n = 1 : size(rectangles,1)
%     B = rectangles{n,1};
%     B = interpolation.clock_sort(B);
% 
%     M=[];
%     for m = 1:size(B_tih,1)
%         [in, on] = inpolygon(B_tih(m),L_tih(m),B(:,1), B(:,2));
%         if in || on
%             M = [M;B_tih(m),L_tih(m),d_gf(m)];
%         end
%     end
%     inTih = [inTih;{M}];
% 
%     M=[];
%     for m = 1:size(B_EGM,1)
%         [in, on] = inpolygon(B_EGM(m),L_EGM(m),B(:,1), B(:,2));
%         if in || on
%             M = [M;B_EGM(m),L_EGM(m),dgs_EGM(m)];
%         end
%     end
%     inEGM = [inEGM;{M}];
% end
% d = @(a,b,c) acosd(sind(a(1)).*sind(b)+cosd(a(1)).*cosd(b).*cosd(c-a(2)));
% 
% DGL = [];
% for n = 1 : size(rectangles,1)
%     if isempty(inTih{n})
%         DGL = [DGL;0];
%     else
%         if size(inTih{n},1) == 1
%             dgf = inTih{n}(:,3);
%             del = 1./d([rectangles{n,2:3}],inEGM{n}(:,1),inEGM{n}(:,2));
%             dgG = del'*inEGM{n}(:,3)/sum(del);
%             DGL = [DGL;dgf-dgG];
%         else
%             del = 1./d([rectangles{n,2:3}],inTih{n}(:,1),inTih{n}(:,2));
%             dgf = del'*inTih{n}(:,3)/sum(del);
%             del = 1./d([rectangles{n,2:3}],inEGM{n}(:,1),inEGM{n}(:,2));
%             dgG = del'*inEGM{n}(:,3)/sum(del);
%             DGL = [DGL;dgf-dgG];
%         end
%     end
% end
% 
% stredy = [[rectangles{:,2}]',[rectangles{:,3}]',DGL];
% 
% figure(10)
% scatter(rectangles{1,1}(:,1),rectangles{1,1}(:,2))
% hold on
% scatter(B_EGM,L_EGM)

oblasti = {};
for n = 1:size(Body,1)
    stredy = calculate_stredy({grid{1,n}},B_tih,L_tih,d_gf,B_EGM,L_EGM,dgs_EGM);
    oblasti = [oblasti,stredy];
end
%% 4.0 výpočet lokální odlehlsoti
BODY =  [Body,Body_A(:,5:end)];
uhel = @(psi) 1./sin(psi/2) + 1 - 5*cos(psi) - 3*cos(psi).*log(sin(psi/2)+sin(psi/2).^2) - 6*sin(psi/2);
d = @(a,b,c) acos(sin(a(1)).*sin(b)+cos(a(1)).*cos(b).*cos(c-a(2)));

pr = pi/180;
Nl=[];
for n = 1:size(BODY,1)
    B = BODY(n,1:2)*pr;
    ygrs80 = (a * ya * cos(B(1)).^2 +  b * yb * sin(B(1)).^2) ./ sqrt(a^2 * cos(B(1)).^2 + b^2 * sin(B(1)).^2)/10^(-5);
    A = oblasti{n};
    psi = d(B,A(:,1)*pr,A(:,2)*pr);
    dN = sum(R/(4*pi*ygrs80) * uhel(psi) .* A(:,3) .* cos(A(:,1)*pr) * dB/60*pr * dL/60*pr);
    Nl = [Nl,dN];
end
%% 5.0 výpočet globální odlehlosti
Body_vys = [BODY(:,1:2),BODY(:,3)+Nl'];

Vys = [Nl',BODY(:,3),BODY(:,3)+Nl'];
Vys  = round(Vys,3);

function stredy = calculate_stredy(grid,B_tih,L_tih,d_gf,B_EGM,L_EGM,dgs_EGM)
    lat = unique(grid{1}(:,1)); % Unique latitudes
    lon = unique(grid{1}(:,2)); % Unique longitudes
    
    % Grid size
    numRows = length(lat);
    numCols = length(lon);
    
    % Initialize a cell array to hold the corners of each rectangle
    rectangles = {};
    
    % Loop through the grid to extract rectangle corners
    for i = 1:numRows-1
        for j = 1:numCols-1
            % Extract the four corners
            corners = [
                lat(i), lon(j);       % Top-left
                lat(i), lon(j+1);     % Top-right
                lat(i+1), lon(j+1);   % Bottom-right
                lat(i+1), lon(j)      % Bottom-left
            ];
            
            % Store in cell array
            rectangles = [rectangles; {corners}, mean(corners(:,1)), mean(corners(:,2))];
        end
    end
    
    inTih = {};
    inEGM = {};
    for n = 1 : size(rectangles,1)
        B = rectangles{n,1};
        B = interpolation.clock_sort(B);
    
        M=[];
        for m = 1:size(B_tih,1)
            [in, on] = inpolygon(B_tih(m),L_tih(m),B(:,1), B(:,2));
            if in || on
                M = [M;B_tih(m),L_tih(m),d_gf(m)];
            end
        end
        inTih = [inTih;{M}];
    
        M=[];
        for m = 1:size(B_EGM,1)
            [in, on] = inpolygon(B_EGM(m),L_EGM(m),B(:,1), B(:,2));
            if in || on
                M = [M;B_EGM(m),L_EGM(m),dgs_EGM(m)];
            end
        end
        inEGM = [inEGM;{M}];
    end
    d = @(a,b,c) acosd(sind(a(1)).*sind(b)+cosd(a(1)).*cosd(b).*cosd(c-a(2)));
    
    DGL = [];
    for n = 1 : size(rectangles,1)
        if isempty(inTih{n})
            DGL = [DGL;0];
        else
            if size(inTih{n},1) == 1
                dgf = inTih{n}(:,3);
                del = 1./d([rectangles{n,2:3}],inEGM{n}(:,1),inEGM{n}(:,2));
                dgG = del'*inEGM{n}(:,3)/sum(del);
                % dgG = mean(inEGM{n}(:,3));
                DGL = [DGL;dgf-dgG];
            else
                del = 1./d([rectangles{n,2:3}],inTih{n}(:,1),inTih{n}(:,2));
                dgf = del'*inTih{n}(:,3)/sum(del);
                del = 1./d([rectangles{n,2:3}],inEGM{n}(:,1),inEGM{n}(:,2));
                dgG = del'*inEGM{n}(:,3)/sum(del);
                % dgG = mean(inEGM{n}(:,3));
                DGL = [DGL;dgf-dgG];
            end
        end
    end
    
    stredy = [[rectangles{:,2}]',[rectangles{:,3}]',DGL];
end