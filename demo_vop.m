% Run from the extracted VOP folder.
Q=cat(3,diag([.2 1.2]),diag([.4 .2]),diag([.1 1.5]));
[A,g,info]=vop2011(Q,.10); % u=.15
assert(isequal(double(g),[1;2;1]));
assert(norm(A(:,:,1)-diag([.2 1.5]))<1e-12 && isequal(A(:,:,2),Q(:,:,2)));
check_vop(Q,A,g,info,[eye(2),[1;1i]/sqrt(2)]);
S=load('fixture.mat');
Q=from_pairs(S.X,8);
assert(norm(Q(:,:,1)-S.first,'fro')<1e-12);
[A,g,info]=vop2011(Q,.05);
report=check_vop(Q,A,g,info,S.W);
assert(max(abs(report.exact-S.exact))<1e-10);
assert(max(abs(report.estimate-S.estimate))<1e-9);
figure; scatter(report.exact,report.estimate,10,'filled'); hold on
x=[0 max(report.exact)]; plot(x,x,'k-',x,x+info.u,'r--');
axis equal; grid on; xlabel('Full peak SAR'); ylabel('VOP peak SAR');
legend('Unit-norm RF shims','Identity','Upper bound','Location','best');
