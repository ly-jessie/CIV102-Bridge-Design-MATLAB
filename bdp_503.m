clear all

%% 0. Initialize Parameters
L = 1200; % Length of bridge
n = 1200; % Discretize into 1 mm seg.
P = 452; % Total weight of train [N]
x = linspace(0, L, n+1); % x-axis
% Height of bridge
h = 100; % INPUT

%% 1. SFD, BMD under train loading
x_train = [52 228 392 568 732 908]; % Train Load Locations
P_train = [135/904 135/904 135/904 135/904 182/904 182/904] * P; % Load Case 2
% P_train = [1/6 1/6 1/6 1/6 1/6 1/6] * P; % Load Case 1
% P_train = [1.529/3.629/2 1.529/3.629/2 1/3.629/2 1/3.629/2 1.1/3.629/2
% 1.1/3.629/2] * P; % Load case 2 subsequent passes

% locations of train
train_location = -908:10:1148;
n_train = length(train_location); % num of train locations

SFDi = zeros(n_train, n+1); % 1 SFD for each train loc.
BMDi = zeros(n_train, n+1); % 1 BMD for each train loc.

% Solve for SFD and BMD with the train at different locations

for i = 1:n_train
    % location of point load 
    x_point_load = x_train + train_location(i);

    % only consider point loads on the beam
    on_beam = (x_point_load >= 0) & (x_point_load <= L);

    x_applied = x_point_load(on_beam);
    P_applied = P_train(on_beam);

    % sum of moments at A eqn
    R_B = sum(P_applied .* x_applied) / L;

    % sum of Fy eqn
    R_A = sum(P_applied) - R_B;

    % construct applied loads
    % w(x)

    % SFD = num. integral(w)
    V = zeros(1,n+1);
    for j = 1:n+1
        V(j) = R_A - sum(P_applied(x_applied <= x(j)));
    end

    % BMD = num. integral(SFD)
    M = zeros(1,n+1);
    for j = 1:n+1
        M(j) = R_A*x(j) - sum(P_applied(x_applied <= x(j)) .* (x(j) - x_applied(x_applied <= x(j))));
    end
    
    % Store the shear and moment values 
    SFDi(i,:) = V;
    BMDi(i,:) = M;
end

SFD = max(abs(SFDi)); % SFD envelope
BMD = max(BMDi); % BMD envelope


% SFD and BMD envelopes
figure(Name="Envelopes");

subplot(2,1,1)
plot(x,SFD)
grid on
title('Shear Force Envelope')
xlabel('Distance (mm)')
ylabel('Shear Force (N)')

subplot(2,1,2)
plot(x,BMD)
grid on
title('Bending Moment Envelope')
xlabel('Distance (mm)')
ylabel('Bending Moment (N mm)')

maxM = max(BMD)
maxV = max(SFD)


%% 2. Define Bridge Parameters
% = xc, bft, tft,
% x_c: Location, x, of cross-section change
% bft: Top Flange Width
% tft: Top Flange Thickness
param = [0, 100, 1.27;
    400, 100, 1.27;
    800, 100, 1.27;
    L, 100, 1.27];

% Extracting user input assuming linear relationship
bft = interp1(param(:,1), param(:,2), x);
tft = interp1(param(:,1), param(:,3), x); 

%% 3. Calculate Sectional Properties
% ybar: location of centroidal axis from the bottom
ybar = 63.6; % INPUT
ybot = ybar;
ytop = h - ybot;

% I
I = 3114000; % INPUT

% Q at centroidal axis
Qcent = 11099.96; % INPUT
% Q at glue location
Qglue = 8923.02; % INPUT

% b (thickness) at centroidal axis
bcent = 1.27; % INPUT
% b (thickness) for glue
bglue = 20; % INPUT

% 4. Calculate Applied Stress
S_top = BMD * ytop / I; % top in compression
S_bot = BMD * ybot / I; % bot in tension
T_cent = SFD * Qcent / (I * bcent);
T_glue = SFD * Qglue / (I * bglue);

%% 5. Material and Thin Plate Buckling Capacities
E = 4000;
mu = 0.2;
S_tens = 30;
S_comp = 6;
T_max = 4;
T_glue_max = 2;

% b: width of the section we are concerned with
% edge-to-edge or edge-to-centre
% for Case 1: distance between middle of supports 
b_c1 = 58.73; % INPUT
% for Case 2: distance from middle of one support to the edge of overhang
b_c2 = 20.635; % INPUT
% for case 3: distance from ybar to bottom of top flange (height of web
% that is in compression) 
b_c3 = 33.86; % INPUT
% for shear buckling: height of web
h_web = 96.19; % INPUT

% t: thickness of the plate we are concerned with
% thickness of the top flange
t_top = 2.54; % INPUT
% thickness of the web
t_web = 1.27; % INPUT

% a: distance between the diaphragms
% use a_max
a_max = 1210/6; % INPUT

% Case 1: both sides are restrained (the middle of I and PI beams)
S_buck1 = 4*(pi^2)*E / (12*(1-(mu^2))) * (t_top/b_c1)^2;
% Case 2: one side is restrained (the overhangs)
S_buck2 = 0.425*(pi^2)*E / (12*(1-(mu^2))) * (t_top/b_c2)^2;
% Case 3: subjected to non-constant stress (web in compression)
S_buck3 = 6*(pi^2)*E / (12*(1-(mu^2))) * (t_web/b_c3)^2;
% Shear buckling, failure in web
T_buck = 5*(pi^2)*E / (12*(1-(mu^2))) * ((t_web/h_web)^2 + (t_web/a_max)^2);


%% 6. FOS
FOS_tens = S_tens ./ S_bot;
FOS_comp = S_comp ./ S_top; 
FOS_buck1 = S_buck1 ./ S_top;
FOS_buck2 = S_buck2 ./ S_top;
FOS_buck3 = S_buck3 ./ S_top;

FOS_shear = T_max ./ T_cent;
FOS_glue = T_glue_max ./ T_glue;
FOS_buckV = T_buck ./ T_cent;

%% 7. Min FOS and the failure load Pfail
min_FOS_tens = min(FOS_tens);
min_FOS_comp = min(FOS_comp);
min_FOS_buck1 = min(FOS_buck1);
min_FOS_buck2 = min(FOS_buck2);
min_FOS_buck3 = min(FOS_buck3);

min_FOS_shear = min(FOS_shear);
min_FOS_glue = min(FOS_glue);
min_FOS_buckV = min(FOS_buckV);

min_FOS_array = [min_FOS_tens; min_FOS_comp; min_FOS_buck1; min_FOS_buck2; min_FOS_buck3; min_FOS_shear; min_FOS_glue; min_FOS_buckV];
min_FOS = min(min_FOS_array)

% Pfail 
P_fail_array = min_FOS_array * P
P_fail = min(P_fail_array)

failure_names = ["Tension"; "Compression"; "Buckling 1"; "Buckling 2"; "Buckling 3"; "Shear"; "Glue"; "Shear Buckling"];

Results = table(failure_names, min_FOS_array, P_fail_array);
disp(Results)

%% 8. Vfail and Mfail
Mf_tens = FOS_tens .* BMD;
Mf_comp = FOS_comp .* BMD;
Mf_buck1 = FOS_buck1 .* BMD;
Mf_buck2 = FOS_buck2 .* BMD;
Mf_buck3 = FOS_buck3 .* BMD;

Vf_shear = FOS_shear .* SFD;
Vf_glue = FOS_glue .* SFD;
Vf_buckV = FOS_buckV .* SFD;


%% 9. Output plots of Vfail and Mfail

figure(Name="Failure modes");

% Matboard shear failure 
subplot(2,3,1)
hold on; grid on; grid minor;
% Plot shear failure capacity (red)
plot(x, Vf_shear, 'r')
% Plot the negative of shear failure capacity (red)
plot(x, -Vf_shear, 'r')
% Plot individual shear forces at positions along the beam (black)
plot(x, SFDi, 'k');
% Horizontal thick line at shear = 0
plot([0, L], [0, 0], 'k', 'LineWidth', 2)
legend('Matboard Shear Failure')
xlabel('Distance along bridge (mm)')
ylabel('Shear Force (N)')
hold off 

% Glue shear failure 
subplot(2,3,2)
hold on; grid on; grid minor;
% Plot shear failure capacity (red)
plot(x, Vf_glue, 'r')
% Plot the negative of shear failure capacity (red)
plot(x, -Vf_glue, 'r')
% Plot individual shear forces at positions along the beam (black)
plot(x, SFDi, 'k');
% Horizontal thick line at shear = 0
plot([0, L], [0, 0], 'k', 'LineWidth', 2)
legend('Glue Shear Failure')
xlabel('Distance along bridge (mm)')
ylabel('Shear Force (N)')
hold off

% Matboard shear buckling failure
subplot(2,3,3)
hold on; grid on; grid minor;
% Plot shear buckling failure capacity (red)
plot(x, Vf_buckV, 'r')
% Plot the negative of shear failure capacity (red)
plot(x, -Vf_buckV, 'r')
% Plot individual shear forces at positions along the beam (black)
plot(x, SFDi, 'k');
% Horizontal thick line at shear = 0
plot([0, L], [0, 0], 'k', 'LineWidth', 2)
legend('Matboard Shear Buckling Failure')
xlabel('Distance along bridge (mm)')
ylabel('Shear Force (N)')
hold off

% Matboard tension & compression failure
subplot(2,3,4)
hold on; grid on; grid minor;
% Plot tension failure capacity (blue)
plot(x, Mf_tens, 'b')
% Plot the compression failure capacity (red)
plot(x, Mf_comp, 'r')
% Plot individual bending moments at positions along the beam (black)
plot(x, BMDi, 'k');
% Horizontal thick line at shear = 0
plot([0, L], [0, 0], 'k', 'LineWidth', 2)
legend('Matboard Tension Failure', 'Matboard Compression Failure')
xlabel('Distance along bridge (mm)')
ylabel('Bending Moment (Nmm)')
hold off

% Matboard buckling failure, top flange
subplot(2,3,5)
hold on; grid on; grid minor;
% Plot case 1 buckling failure capacity (blue)
plot(x, Mf_buck1, 'b')
% Plot case 2 buckling failure capacity (red)
plot(x, Mf_buck2, 'r')
% Plot individual bending moments at positions along the beam (black)
plot(x, BMDi, 'k');
% Horizontal thick line at shear = 0
plot([0, L], [0, 0], 'k', 'LineWidth', 2)
legend('Matboard Buckling Failure: Case 1 (middle)', 'Matboard Buckling Failure: Case 2 (overhangs)')
xlabel('Distance along bridge (mm)')
ylabel('Bending Moment (Nmm)')
hold off

% Matboard buckling failure, webs
subplot(2,3,6)
hold on; grid on; grid minor;
% Plot case 3 buckling failure capacity (red)
plot(x, Mf_buck3, 'r')
% Plot individual bending moments at positions along the beam (black)
plot(x, BMDi, 'k');
% Horizontal thick line at shear = 0
plot([0, L], [0, 0], 'k', 'LineWidth', 2)
legend('Matboard Buckling Failure: Case 3 (web)')
xlabel('Distance along bridge (mm)')
ylabel('Bending Moment (Nmm)')
hold off