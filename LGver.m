%% Q400-style four-bar retraction mechanism (leg + drag stay) - final design verification
% Points: A (fixed, frame pivot for bracket), B (bracket->leg pivot),
%         C (leg->stay attachment, near axle), D (fixed, frame pivot for stay)
clear; clc; close all;

%% Link lengths (cm), synthesized for a 30x30 cm build envelope
A_B = 7.0;
B_C = 6.6;
C_D = 12.0;
A_D = 15.5;
B_F = 11.5;   % B to axle end F (wheel side of the leg)
R   = 3.5;    % wheel radius

%% Fixed pivots (A and D on the frame; ground link A-D)
A = [0.0, 0.0];
D = [A_D, 0.0];

%% Sweep leg angle: t=0 (extended, leg straight down) -> t=90 (retracted, aft/horizontal)
t_vals = linspace(0, 90, 361);
theta2 = deg2rad(-90 + t_vals);

n = numel(t_vals);
B_all = zeros(n,2); F_all = zeros(n,2); C_all = zeros(n,2);
mu_all = nan(n,1); valid_all = false(n,1);

C_prev = [];
for i = 1:n
    th = theta2(i);
    B = A + A_B*[cos(th), sin(th)];
    F = A + (A_B+B_F)*[cos(th), sin(th)];
    B_all(i,:) = B; F_all(i,:) = F;

    d = norm(D - B);
    if d < abs(B_C-C_D) || d > (B_C+C_D)
        valid_all(i) = false;
        continue
    end

    a = (B_C^2 - C_D^2 + d^2) / (2*d);
    h = sqrt(max(B_C^2 - a^2, 0));
    P = B + a*(D-B)/d;
    perp = [-(D(2)-B(2)), (D(1)-B(1))] / d;
    C1 = P + h*perp;
    C2 = P - h*perp;

    if isempty(C_prev)
        % pick the branch closer to the frame line (matches the photo's layout)
        if C1(2) > C2(2)
            C = C1;
        else
            C = C2;
        end
    else
        if norm(C1-C_prev) < norm(C2-C_prev)
            C = C1;
        else
            C = C2;
        end
    end
    C_prev = C;
    C_all(i,:) = C;
    valid_all(i) = true;

    v1 = B - C; v2 = D - C;
    mu_all(i) = acosd( dot(v1,v2) / (norm(v1)*norm(v2)) );
end

%% Diagnostics
fprintf('All positions valid (no toggle): %d\n', all(valid_all));
fprintf('Transmission angle range: %.1f to %.1f deg\n', min(mu_all), max(mu_all));

allpts = [A; D; B_all; F_all; C_all; F_all+R; F_all-R];
w = max(allpts(:,1)) - min(allpts(:,1));
h = max(allpts(:,2)) - min(allpts(:,2));
fprintf('Bounding box: %.2f x %.2f cm (30x30 margin: %.2f x %.2f)\n', w, h, 30-w, 30-h);

%% Plot mechanism at extended / mid / retracted, plus transmission angle curve
figure('Position',[100 100 1000 450]);
subplot(1,2,1); hold on; axis equal; grid on;
[~, idx_mid] = min(abs(t_vals-45));
idxs = [1, idx_mid, n];
labels = {'Extended (t=0)','Mid (t=45)','Retracted (t=90)'};
colors = {[0.85 0.29 0.12],[0.91 0.65 0.23],[0.37 0.37 0.35]};
for k = 1:3
    idx = idxs(k);
    B = B_all(idx,:); F = F_all(idx,:); C = C_all(idx,:);
    plot([A(1) B(1)], [A(2) B(2)], '-o', 'Color', colors{k}, 'DisplayName', labels{k});
    plot([B(1) F(1)], [B(2) F(2)], '-o', 'Color', colors{k}, 'HandleVisibility','off');
    plot([C(1) D(1)], [C(2) D(2)], '--', 'Color', colors{k}, 'HandleVisibility','off');
    th_c = linspace(0,2*pi,50);
    plot(F(1)+R*cos(th_c), F(2)+R*sin(th_c), '-', 'Color', colors{k}, 'HandleVisibility','off');
end
plot(A(1),A(2),'ks', D(1),D(2),'ks','HandleVisibility','off');
legend('Location','best'); title('Mechanism positions'); xlabel('x (cm)'); ylabel('y (cm)');

subplot(1,2,2);
plot(t_vals, mu_all, 'Color',[0.85 0.29 0.12],'LineWidth',1.5); hold on; grid on;
yline(40,':'); yline(140,':');
xlabel('Leg swing t (deg)'); ylabel('Transmission angle (deg)');
title('Transmission angle across sweep');