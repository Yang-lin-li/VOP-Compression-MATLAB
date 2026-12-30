function Q=from_pairs(X,c)
% X: N x (2*c^2), Re00 Im00 Re01 Im01 ... Re77 Im77.
assert(isreal(X) && size(X,2)==2*c*c && isfloat(X));
M=complex(X(:,1:2:end),X(:,2:2:end));
Q=permute(reshape(M.',c,c,[]),[2 1 3]); % row-major, no conjugation
end
