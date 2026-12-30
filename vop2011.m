function [A,g,info] = vop2011(Q,ratio)
% Eichfelder & Gebhardt, MRM 2011, Eq. (9), spectral norm.
% Q(:,:,n) is one local SAR matrix. g(n) indexes its VOP in A.
if nargin<2, ratio=0.05; end
validateattributes(ratio,{'double'},{'scalar','real','finite','nonnegative'});
[c,d,N]=size(Q);
assert(isnumeric(Q) && ndims(Q)<=3 && c==d && c>0 && N>0);
peak=zeros(N,1);
for n=1:N
    B=double(Q(:,:,n));
    assert(all(isfinite(B(:))) && norm(B-B','fro')<=1e-8*norm(B,'fro'), ...
        'Invalid or non-Hermitian matrix at index %d',n);
    e=eig(H(B));
    assert(min(e)>=-1e-8*max(abs(e)),'Non-PSD input at index %d',n);
    peak(n)=max(e);
end
L=max(peak); u=ratio*L;
A=zeros(c,c,0); g=zeros(N,1,'uint32'); k=0;
core=[]; budget=[];
while true
    r=find(g==0);
    if isempty(r), break; end
    k=k+1;
    [~,p]=max(peak(r)); i=r(p); r(p)=[];
    C=H(double(Q(:,:,i))); Z=zeros(c);
    core(k)=i; g(i)=k;
    % d = -lambda_min(C-B). Already dominated matrices cost nothing.
    dist=zeros(numel(r),1);
    for j=1:numel(r)
        dist(j)=max(eig(H(double(Q(:,:,r(j)))-C)));
    end
    g(r(dist<=0))=k;
    % d>u cannot pass since Z <= u*I. Keep the sorted prefix.
    idx=find(dist>0 & dist<=u);
    [~,order]=sort(dist(idx),'ascend');
    for j=reshape(r(idx(order)),1,[])
        D=H(double(Q(:,:,j))-C-Z);
        [V,E]=eig(D);
        T=H(Z+V*diag(max(real(diag(E)),0))*V');
        if norm(T,2)>u, break; end
        Z=T; g(j)=k;
    end
    A(:,:,k)=H(C+Z); budget(k)=norm(Z,2);
end
info=struct('L',L,'u',u,'core',core,'normZ',budget,'counts',accumarray(double(g),1));
end
function B=H(B)
B=(B+B')/2;
end
