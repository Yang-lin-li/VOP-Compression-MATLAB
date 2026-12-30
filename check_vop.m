function report=check_vop(Q,A,g,info,W)
% Check matrix inequalities, then compare static RF shims column by column.
N=size(Q,3); K=size(A,3);
assert(numel(g)==N && all(g>=1 & g<=K));
tol=1e-9*max(info.L,realmin);
margin=inf;
for k=1:K
    Z=A(:,:,k)-double(Q(:,:,info.core(k)));
    assert(norm(Z,2)<=info.u+tol && min(eig((Z+Z')/2))>=-tol);
end
for i=1:N
    D=A(:,:,g(i))-double(Q(:,:,i));
    margin=min(margin,min(eig((D+D')/2)));
end
assert(margin>=-tol,'Matrix dominance failed');
exact=peaks(Q,W); estimate=peaks(A,W);
gap=estimate-exact; power=sum(abs(W).^2,1);
assert(all(gap>=-tol*power & gap<=(info.u+tol)*power));
report=struct('minMargin',margin,'exact',exact,'estimate',estimate,'gap',gap);
fprintf('%d -> %d VOPs, u=%g, min margin=%g, gap=[%g,%g]\n', ...
    N,K,info.u,margin,min(gap),max(gap));
end
function s=peaks(B,W)
s=-inf(1,size(W,2));
for j=1:size(B,3)
    s=max(s,real(sum(conj(W).*(double(B(:,:,j))*W),1)));
end
end
