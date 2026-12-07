% clc
% close all
% clear all
global m n alpha Ktheta Ks Kl Cs Cl Ctheta
global damp_theta damp_u
global Time load_Time delta_y
global progress gamma hori_shift vert_shift
global strain stress count ang_b m0 w0 k_contact
global input_design design_id folder_name_



rc_m = 2; rc_n = 2; % a two-by-two unit cell

%% User defined parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% file = 'design_input';
real_time = input_design(1);

p_m = 4; p_n = 3; % structure size (number of unit cells)
% -----------------------------------
alpha = 1.73; % normalized inertia
% hinge stiffness
coe = 8;
kl = 280./coe;
Ktheta = 0.009; %0.0075 % normalized torsional stiffness
Ks = 0.37; %3.40e-01 % normalized shearing stiffness
Kl = 1;	% 1 with no change
gamma = -0.45; %-0.2
k_contact = 0.25; %5.54e-02
Cs = 0.09; Cl = 0.18; Ctheta = 0.002;

damp = 0.15; % damping coefficient
damp_theta = damp; damp_u = damp;
% loading conditions
comp_per = 0.25; % maximal compression strain
FrameN  = 100; % output frame number

load_Time = real_time./(sqrt(0.0035112./kl)).*sqrt(coe);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Derived parameters
n = rc_n*p_n+2; m = rc_m*p_m; % total size of the system (number of quadrilaterals)

delta_y = -comp_per*(n-1);
DoF_total = input_design(2:end);
indices = [1:3:length(DoF_total), 2:3:length(DoF_total)];
indices = sort(indices);
DoF_theta = DoF_total(3:3:end);
DoF_vertices = DoF_total(indices);


DoF_vertices_controlled_by_theta = zeros(length(DoF_theta).*4,1);
for i = 1:length(DoF_theta)
    DoF_vertices_controlled_by_theta(4.*i-2) = (DoF_vertices(2.*i+2)+DoF_vertices(2.*i))./2 + tan(DoF_theta(i)).*(-0.5-(DoF_vertices(2.*i+1)+DoF_vertices(2.*i-1))./2);
    DoF_vertices_controlled_by_theta(4.*i)   = (DoF_vertices(2.*i+2)+DoF_vertices(2.*i))./2 + tan(DoF_theta(i)).*(0.5-(DoF_vertices(2.*i+1)+DoF_vertices(2.*i-1))./2);
end

DoF_total_alt = zeros(length(DoF_vertices)+length(DoF_vertices_controlled_by_theta),1);
DoF_total_alt(1:6:end) = DoF_vertices(1:2:end);
DoF_total_alt(2:6:end) = DoF_vertices(2:2:end);
DoF_total_alt(3:6:end) = DoF_vertices_controlled_by_theta(1:4:end);
DoF_total_alt(4:6:end) = DoF_vertices_controlled_by_theta(2:4:end);
DoF_total_alt(5:6:end) = DoF_vertices_controlled_by_theta(3:4:end);
DoF_total_alt(6:6:end) = DoF_vertices_controlled_by_theta(4:4:end);


hori_shift =zeros([2,n,m+1]);
vert_shift = zeros([2,n+1,m]);

vert_shift(1,2:n,1) = DoF_total_alt(1:6:end);
vert_shift(2,2:n,1) = DoF_total_alt(2:6:end);

hori_shift(1,2:n-1,1) = DoF_total_alt(3:6:end);
hori_shift(2,2:n-1,1) = DoF_total_alt(4:6:end);
hori_shift(1,2:n-1,2) = DoF_total_alt(5:6:end);
hori_shift(2,2:n-1,2) = DoF_total_alt(6:6:end);

for i = 2:m
    vert_shift(1,2:n,i) = -vert_shift(1,2:n,i-1);
    vert_shift(2,2:n,i) = vert_shift(2,2:n,i-1);
end

for i = 3:2:m+1
    hori_shift(1,2:n-1,i) = -hori_shift(1,2:n-1,i-2);
    hori_shift(2,2:n-1,i) = hori_shift(2,2:n-1,i-2);
end

for i = 4:2:m+1
    hori_shift(1,2:n-1,i) = -hori_shift(1,2:n-1,i-2);
    hori_shift(2,2:n-1,i) = hori_shift(2,2:n-1,i-2);
end


Time = load_Time;
y0 = 0.00001.*(rand(m*n*6,1)-0.5); % Initial value for variables

% edge vectors
for i = 1:n
    for j = 1:m
        R0_right = [+0.5,0]' + hori_shift(:,i,j+1);
        R0_left = [-0.5,0]' + hori_shift(:,i,j);
        R0_up = [0,+0.5]' + vert_shift(:,i+1,j);
        R0_down = [0,-0.5]' + vert_shift(:,i,j);
        ev(:,i,j,1) = R0_up - R0_right;
        ev(:,i,j,2) = R0_left - R0_up;
        ev(:,i,j,3) = R0_down - R0_left;
        ev(:,i,j,4) = R0_right - R0_down;
    end
end

ang_b = NaN([n,m,4,2]);
for i = 1:n
    for j = 1:m
        if j<m % there is a right neighbour
            ang_b(i,j,1,1) = ang_bet(ev(:,i,j,4),-ev(:,i,j+1,3));
            ang_b(i,j,1,2) = ang_bet(ev(:,i,j,1),-ev(:,i,j+1,2));
        end
        if i<n % there is a up neighbour
            ang_b(i,j,2,1) = ang_bet(ev(:,i,j,1),-ev(:,i+1,j,4));
            ang_b(i,j,2,2) = ang_bet(ev(:,i,j,2),-ev(:,i+1,j,3));
        end
        if j>1 % there is a left neighbour
            ang_b(i,j,3,1) = ang_bet(ev(:,i,j,2),-ev(:,i,j-1,1));
            ang_b(i,j,3,2) = ang_bet(ev(:,i,j,3),-ev(:,i,j-1,4));
        end
        if i>1 % there is a bot neighbour
            ang_b(i,j,4,1) = ang_bet(ev(:,i,j,3),-ev(:,i-1,j,2));
            ang_b(i,j,4,2) = ang_bet(ev(:,i,j,4),-ev(:,i-1,j,1));
        end
    end
end

%% ODE45 solver
progress = 0; count = 0;
tic;
[T,Yout] = ode45('ODE',[0,Time], y0); %Test Mark

filename = fullfile(folder_name_, ['case', num2str(design_id), '.mat']);
save(filename,'input_design','strain','stress');


