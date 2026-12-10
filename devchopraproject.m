clear; clc; close all;

v1 = [2; 1]; v2 = [1; 3]; B = [v1, v2]; w = [5; 5];
c = B \ w;                                      % Basis coordinates of w
d1 = [2; 1]; d2 = [-4; -2]; D = [d1, d2];       % Dependent (d2 = -2*d1)

fprintf('2D Indep: rank=%d, det=%.2f, cond=%.4f, c=[%.1f, %.1f]\n', ...
    rank(B), det(B), cond(B), c(1), c(2));
fprintf('2D Dep:   rank=%d, det=%.2f (1D Line Span)\n', rank(D), det(D));

figure('Color','w','Position',[80 80 1050 450]);
subplot(1,2,1); hold on; grid on; axis equal;
for k = -2:3                                    % Basis grid lines
    p1 = k*v1 - 2*v2; p2 = k*v1 + 3*v2; plot([p1(1) p2(1)],[p1(2) p2(2)],'Color',[.78 .86 .95]);
    q1 = -2*v1 + k*v2; q2 = 3*v1 + k*v2; plot([q1(1) q2(1)],[q1(2) q2(2)],'Color',[.78 .86 .95]);
end
fill([0 v1(1) v1(1)+v2(1) v2(1)],[0 v1(2) v1(2)+v2(2) v2(2)],[.2 .55 .85],'FaceAlpha',.18,'EdgeColor','none');
h1 = quiver(0,0,v1(1),v1(2),0,'b','LineWidth',2.2);
h2 = quiver(0,0,v2(1),v2(2),0,'r','LineWidth',2.2);
h3 = quiver(0,0,w(1),w(2),0,'g','LineWidth',2.2);
plot([0 2*v1(1) w(1)],[0 2*v1(2) w(2)],'--k');
xlim([-3.5 6.5]); ylim([-3 6.5]); xlabel('x_1'); ylabel('x_2');
title('Independent Basis: rank=2, |det(B)|=5');
legend([h1 h2 h3],{'v_1=[2,1]^T','v_2=[1,3]^T','w=2v_1+v_2=[5,5]^T'},'Location','northwest');

subplot(1,2,2); hold on; grid on; axis equal;
t = -3:0.1:3;
hs = plot(t*d1(1), t*d1(2), 'm', 'LineWidth', 2.2);
hd1 = quiver(0,0,d1(1),d1(2),0,'b','LineWidth',2.2);
hd2 = quiver(0,0,d2(1),d2(2),0,'r','LineWidth',2.2);
ho = scatter(w(1), w(2), 55, 'k', 'filled');
plot([w(1) 6],[w(2) 3],':k');
xlim([-5.5 6.5]); ylim([-3.5 6]); xlabel('x_1'); ylabel('x_2');
title('Dependent Vectors: rank=1, det(D)=0');
legend([hs hd1 hd2 ho],{'Span: y=0.5x','d_1=[2,1]^T','d_2=-2d_1','w (Not in Span)'},'Location','northwest');
saveas(gcf, 'Figure1_2D_Span_Basis.png');

%% 2. 2D Gram-Schmidt Orthonormalization & Angle Conditioning
q1 = v1 / norm(v1);                             % Step 1: Normalize v1
u2 = v2 - dot(q1, v2) * q1;                     % Step 2: Subtract projection
q2 = u2 / norm(u2);                             % Step 3: Normalize u2
Q = [q1, q2];
fprintf('2D Gram-Schmidt error ||Q''Q - I||_F = %.2e\n', norm(Q'*Q - eye(2),'fro'));

th = linspace(2, 90, 200);
kappa = arrayfun(@(a) cond([1 cosd(a); 0 sind(a)]), th);
area  = sind(th);

figure('Color','w','Position',[100 100 1050 450]);
subplot(1,2,1); hold on; grid on; axis equal;
a = linspace(0, 2*pi, 150); plot(cos(a), sin(a), '--', 'Color', [.6 .6 .6]);
quiver(0,0,v1(1),v1(2),0,'b','LineWidth',2); quiver(0,0,v2(1),v2(2),0,'r','LineWidth',2);
quiver(0,0,q1(1),q1(2),0,'c','LineWidth',2.5); quiver(0,0,q2(1),q2(2),0,'m','LineWidth',2.5);
xlim([-1.6 2.8]); ylim([-1.3 3.4]); xlabel('x_1'); ylabel('x_2');
title('Gram-Schmidt Orthonormal Basis');
legend({'Unit Circle','v_1','v_2','q_1','q_2'},'Location','northwest');

subplot(1,2,2);
yyaxis left;  semilogy(th, kappa, 'b', 'LineWidth', 2); ylabel('Condition Number \kappa_2(B)');
yyaxis right; plot(th, area, '--r', 'LineWidth', 2);    ylabel('Area |det(B)| = sin(\theta)');
grid on; xlabel('Angle \theta (degrees)'); title('Stability vs. Basis Angle');
legend({'\kappa_2(B)','|det(B)| = sin(\theta)'},'Location','east');
saveas(gcf, 'Figure2_2D_ChangeOfBasis_GramSchmidt.png');

r1 = [1; 2; 1]; r2 = -2*r1;                     % Rank 1
u1 = [1; 1; 0]; u2 = [0; 1; 1]; A = [u1, u2];   % Rank 2 (Plane x - y + z = 0)
n  = cross(u1, u2);
W  = [2 1 0; 0 2 1; 1 0 2];                     % Rank 3 (Full R^3, det = 9)
fprintf('3D Ranks: Line=%d, Plane=%d, Full=%d (det=%.2f)\n', ...
    rank([r1 r2]), rank(A), rank(W), det(W));

figure('Color','w','Position',[60 100 1200 400]);
subplot(1,3,1); hold on; grid on; view(35,25);
s = -2:0.2:2; plot3(s*r1(1), s*r1(2), s*r1(3), 'm', 'LineWidth', 2.2);
quiver3(0,0,0,r1(1),r1(2),r1(3),0,'b','LineWidth',2);
quiver3(0,0,0,r2(1),r2(2),r2(3),0,'r','LineWidth',2);
xlabel('x'); ylabel('y'); zlabel('z'); title('Rank 1: 1D Line');
legend({'Span Line','v_1','v_2=-2v_1'},'Location','northwest');

subplot(1,3,2); hold on; grid on; view(35,25);
[S,T] = meshgrid(-1.5:0.3:1.8);
surf(S*u1(1)+T*u2(1), S*u1(2)+T*u2(2), S*u1(3)+T*u2(3), 'FaceColor',[.2 .6 .85], 'FaceAlpha',.35);
quiver3(0,0,0,u1(1),u1(2),u1(3),0,'b','LineWidth',2.2);
quiver3(0,0,0,u2(1),u2(2),u2(3),0,'r','LineWidth',2.2);
quiver3(0,0,0,n(1),n(2),n(3),0,'g','LineWidth',2.2);
xlabel('x'); ylabel('y'); zlabel('z'); title('Rank 2: Plane x-y+z=0');
legend({'Span Plane','u_1','u_2','Normal n'},'Location','northwest');

subplot(1,3,3); hold on; grid on; view(35,25);
quiver3(0,0,0,W(1,1),W(2,1),W(3,1),0,'b','LineWidth',2.2);
quiver3(0,0,0,W(1,2),W(2,2),W(3,2),0,'r','LineWidth',2.2);
quiver3(0,0,0,W(1,3),W(2,3),W(3,3),0,'g','LineWidth',2.2);
xlabel('x'); ylabel('y'); zlabel('z'); title('Rank 3: Full R^3 (Vol=9)');
legend({'w_1=[2,0,1]^T','w_2=[1,2,0]^T','w_3=[0,1,2]^T'},'Location','northwest');
saveas(gcf, 'Figure3_3D_Span_Cases.png');

b = [2; 1; 3];
c_proj = (A'*A) \ (A'*b);                       % Normal equations
b_hat  = A * c_proj;                            % Projection on plane
e      = b - b_hat;                             % Residual (perpendicular)
fprintf('3D Proj: b_hat=[%.4f, %.4f, %.4f], ||e||=%.4f, |b_hat.e|=%.2e\n', ...
    b_hat(1), b_hat(2), b_hat(3), norm(e), abs(dot(b_hat, e)));

alpha = linspace(-2, 5, 100);
dist  = arrayfun(@(z) norm([2;1;z] - A*((A'*A)\(A'*[2;1;z]))), alpha);

figure('Color','w','Position',[100 120 1050 450]);
subplot(1,2,1); hold on; grid on; view(38,24);
[Sp,Tp] = meshgrid(-0.5:0.3:2.5);
surf(Sp*u1(1)+Tp*u2(1), Sp*u1(2)+Tp*u2(2), Sp*u1(3)+Tp*u2(3), 'FaceColor',[.2 .6 .85], 'FaceAlpha',.3);
quiver3(0,0,0,b(1),b(2),b(3),0,'r','LineWidth',2.2);
quiver3(0,0,0,b_hat(1),b_hat(2),b_hat(3),0,'g','LineWidth',2.2);
quiver3(b_hat(1),b_hat(2),b_hat(3),e(1),e(2),e(3),0,'m','LineWidth',2,'LineStyle','--');
xlabel('x'); ylabel('y'); zlabel('z'); title('Orthogonal Projection of b onto Plane');
legend({'Span Plane','Target b','Proj b_{hat}','Residual e'},'Location','northwest');

subplot(1,2,2); hold on; grid on;
plot(alpha, dist, 'b', 'LineWidth', 2.2);
scatter([-1 3], [0 norm(e)], 60, [0 .6 0; .8 .2 .1], 'filled');
xlabel('\alpha in b(\alpha) = [2, 1, \alpha]^T'); ylabel('Distance ||b - b_{hat}||_2');
title('Distance to Plane (Zero at \alpha = -1)');
legend({'||e(\alpha)||_2 = |1+\alpha|/\sqrt{3}','Key Points'},'Location','northwest');
saveas(gcf, 'Figure4_3D_Projection_Error.png');