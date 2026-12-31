function [Ke,fe]=plante(ex,ey,ep,D,eq)
%PLANTE Compute stiffness matrix for a triangular constant-strain element.
%
%   Ke = PLANTE(ex,ey,ep,D)
%   [Ke,fe] = PLANTE(ex,ey,ep,D,eq)
%
%   PLANTE computes the element stiffness matrix Ke and, if requested,
%   the equivalent nodal force vector fe for a triangular constant-strain
%   element (CST).
%
%   Inputs:
%       ex, ey - Node coordinates. 1x3 shared by all elements, or Nx3
%                with one row per element.
%       ep     - Element parameters. 1x2 [ptype t] shared, or Nx2 with
%                one row per element. ptype: 1 = plane stress,
%                2 = plane strain; t = thickness.
%       D      - Constitutive matrix, 3x3, 4x4 or 6x6.
%       eq     - Optional body force [bx by]. 1x2 shared, or Nx2 with
%                one row per element.
%
%   Outputs:
%       Ke     - 6x6xN, page e is the 6x6 stiffness matrix of element e.
%                For one element N=1, MATLAB drops the trailing singleton
%                page, so the result has size 6x6.
%       fe     - Nx6, row e is the 1x6 equivalent nodal force vector of
%                element e.
%
%   Notes:
%       This is a vectorized, teaching-oriented CST implementation based
%       on the sub-block formula in Section 13 of the CST derivation notes:
%         K_ij = t/(4A) * [ d1*bi*bj + d3*ci*cj,  d2*bi*cj + d3*ci*bj ;
%                           d2*ci*bj + d3*bi*cj,  d1*ci*cj + d3*bi*bj ]
%       where dNi/dx = bi/(2A), dNi/dy = ci/(2A).
%
%       Performance details:
%        * No B(3,6,N), DB or BtDB page arrays are stored.
%        * Only the 6 upper-triangular 2x2 sub-blocks (i<=j) are filled;
%          K_ji = K_ij^T supplies the rest.
%        * Standard isotropic D uses the compact d1,d2,d3 formula;
%          general 3x3 Dm uses the full symmetric formula.
%        * The only loops are over the 6 constant node pairs, not over N.
%
%   See also PLANTS, PLANTB, VONMISES.
%
%   Last modified: GitHub Copilot  2026-12-30
%   Reviewed by  : Hying
%   Change log:
%       1. Rewritten for performance using the CST sub-block formula,
%          avoiding temporary B(3,6,N), DB and BtDB page arrays.
%       2. Added the compact isotropic formula for standard D.
%       3. Supports batch inputs: ex, ey (1x3 or Nx3), ep (1x2 or Nx2),
%          and eq (1x2 or Nx2), one element per row.
%       4. Expanded teaching comments for beginners.
%       5. Ke is a page array 6x6xN, with one page per element. Entries
%          are assigned directly to the page dimension without
%          reshape/permute. fe stays a 2-D stacked column vector (6N)x1.
%-------------------------------------------------------------

%% 1. Input organization
% Goal: after this section, ex, ey, ep and eq all have one row per element.
% A user may pass a single element (row vector) or many elements (matrix).
if isvector(ex);  ex=reshape(ex,1,[]);  end
if isvector(ey);  ey=reshape(ey,1,[]);  end
if size(ex,2)~=3 || size(ey,2)~=3
  error('plante: ex and ey must each have 3 columns, one per element node.');
end

if isvector(ep);  ep=reshape(ep,1,[]);  end
if size(ep,2)~=2
  error('plante: ep must be 1x2 (shared) or Nx2 (one row per element).');
end

if nargin<5 || isempty(eq);  eq=[0 0];  end
if isvector(eq);  eq=reshape(eq,1,[]);  end
if size(eq,2)~=2
  error('plante: eq must be 1x2 (shared) or Nx2 (one row per element).');
end

% The element count N is the largest row count among the batch inputs.
% Every input may have 1 row (shared) or N rows (one per element).
nex=size(ex,1);  ney=size(ey,1);
nep=size(ep,1);  neq=size(eq,1);
N=max([nex,ney,nep,neq]);

if nex~=1 && nex~=N
  error('plante: ex must have 1 row (shared) or N rows (one per element).');
end
if ney~=1 && ney~=N
  error('plante: ey must have 1 row (shared) or N rows (one per element).');
end
if nep~=1 && nep~=N
  error('plante: ep must have 1 row (shared) or N rows (one per element).');
end
if neq~=1 && neq~=N
  error('plante: eq must have 1 row (shared) or N rows (one per element).');
end

% Expand shared inputs to N rows so every calculation below is
% "one row = one element".
if nex==1 && N>1;  ex=repmat(ex,N,1);  end
if ney==1 && N>1;  ey=repmat(ey,N,1);  end
if nep==1 && N>1;  ep=repmat(ep,N,1);  end
if neq==1 && N>1;  eq=repmat(eq,N,1);  end

% ptype selects plane stress (1) or plane strain (2).
% All elements in one call must share the same ptype.
ptype=ep(1,1);
if any(ep(:,1)~=ptype)
  error('plante: all elements must use the same ptype.');
end
if ptype~=1 && ptype~=2
  error('plante: ptype must be 1 (plane stress) or 2 (plane strain).');
end
t=ep(:,2);                      % N x 1 thickness, one per element
bx=eq(:,1);  by=eq(:,2);        % N x 1 body force components

if size(D,1)~=size(D,2) || size(D,2)<3
  error('plante: D must be a 3x3, 4x4 or 6x6 square matrix.');
end
colD=size(D,2);

%% 2. Element geometry
% For each element, the 3 nodes are numbered 1,2,3 counter-clockwise.
% Node coordinates: (x1,y1), (x2,y2), (x3,y3).
x1=ex(:,1);  x2=ex(:,2);  x3=ex(:,3);
y1=ey(:,1);  y2=ey(:,2);  y3=ey(:,3);

% 2A = signed area times 2.
% For counter-clockwise nodes dA > 0. Keep the sign: A and b,c must use
% the same sign convention. Do not take abs(dA) here.
dA=(x2-x1).*(y3-y1)-(x3-x1).*(y2-y1);   % dA = 2A
A=dA/2;                                  % signed element area

% Shape-function derivative numerators:
%   dN1/dx = b1/(2A),  dN1/dy = c1/(2A), and similarly for nodes 2 and 3.
% b and c are N x 3: column i belongs to node i, row e to element e.
b=[y2-y3, y3-y1, y1-y2];                % N x 3
c=[x3-x2, x1-x3, x2-x1];                % N x 3

%% 3. In-plane material matrix Dm
% The CST only needs the 3x3 in-plane part:
%   Dm = [ D11 D12 D13 ;
%          D21 D22 D23 ;
%          D31 D32 D33 ]  in the order [sx sy txy].
% If D is already 3x3, it is used directly.
% If D is 4x4/6x6, the in-plane components are at indices [1 2 4]:
%   plane stress : condense D by enforcing sigma_z = 0
%                  Dm = inv( inv(D)(idx,idx) )
%   plane strain : take the in-plane sub-matrix D(idx,idx)
switch ptype
  case 1
    if colD>3
      Cm=inv(D);                 % full compliance matrix
      Dm=inv(Cm([1 2 4],[1 2 4]));  % condense to plane stress
    else
      Dm=D;
    end
  case 2
    if colD>3
      Dm=D([1 2 4],[1 2 4]);     % take in-plane part
    else
      Dm=D;
    end
end

%% 4. Element stiffness: vectorized 2x2 sub-block assembly
% Each node has two dofs (u,v). The 6x6 element matrix has 3x3 blocks:
%   Ke = [ K11 K12 K13 ;
%          K21 K22 K23 ;
%          K31 K32 K33 ]
% where each K_ij is 2x2. Because K_ji = K_ij^T (Dm is symmetric),
% only the 6 blocks with i <= j need to be computed.
s    = t./(4*A);             % factor t/(4A) for each element

% Check whether the compact isotropic formula can be used:
% no normal-shear coupling (D13=D31=D23=D32=0), and D11=D22, D12=D21.
% For standard isotropic plane stress/strain this is true.
tol = 1e-12*max(abs(Dm(:)));
isIso = abs(Dm(1,3))<=tol && abs(Dm(3,1))<=tol && ...
        abs(Dm(2,3))<=tol && abs(Dm(3,2))<=tol && ...
        abs(Dm(1,1)-Dm(2,2))<=tol && abs(Dm(1,2)-Dm(2,1))<=tol;

if isIso
  % Isotropic: only 3 constants are needed.
  d1=Dm(1,1);  d2=Dm(1,2);  d3=Dm(3,3);
else
  % General symmetric 3x3 Dm: use all 6 independent constants.
  a11=Dm(1,1);  a12=Dm(1,2);  a13=Dm(1,3);
  a22=Dm(2,2);  a23=Dm(2,3);  a33=Dm(3,3);
end

% Ke has one 6x6 page per element: Ke(:,:,e) is the matrix of element e.
Ke = zeros(6,6,N);

% Loop over the 3 node pairs i,j (only i <= j, i.e. 6 blocks).
% This is a constant loop of 6 iterations, not a loop over elements.
for i=1:3
  bi=b(:,i);  ci=c(:,i);        % N x 1 vectors for all elements

  for j=i:3
    bj=b(:,j);  cj=c(:,j);      % N x 1 vectors for all elements

    % Products used in the 2x2 sub-block K_ij.
    % Each variable is N x 1, so all elements are computed at once.
    bi_bj = bi.*bj;   bi_cj = bi.*cj;
    ci_bj = ci.*bj;   ci_cj = ci.*cj;

    if isIso
      % Compact isotropic formula from the notes:
      % K_ij = t/(4A) * [ d1*bi*bj + d3*ci*cj,  d2*bi*cj + d3*ci*bj ;
      %                   d2*ci*bj + d3*bi*cj,  d1*ci*cj + d3*bi*bj ]
      k11 = s .* (d1*bi_bj + d3*ci_cj);
      k12 = s .* (d2*bi_cj + d3*ci_bj);
      k21 = s .* (d2*ci_bj + d3*bi_cj);
      k22 = s .* (d1*ci_cj + d3*bi_bj);
    else
      % General symmetric 3x3 Dm sub-block formula (same as B*Dm*B^T).
      k11 = s .* (a11*bi_bj + a13*(bi_cj+ci_bj) + a33*ci_cj);
      k12 = s .* (a12*bi_cj + a23*ci_cj + a13*bi_bj + a33*ci_bj);
      k21 = s .* (a12*ci_bj + a13*bi_bj + a23*ci_cj + a33*bi_cj);
      k22 = s .* (a22*ci_cj + a23*(bi_cj+ci_bj) + a33*bi_bj);
    end

    % Column indices of u_j and v_j in the 6x6 element matrix.
    % k11,k12,k21,k22 are N x 1, so they address the page dimension
    % directly without transpose/reshape.
    cu=2*j-1;  cv=2*j;
    Ke(2*i-1,cu,:)=k11;
    Ke(2*i-1,cv,:)=k12;
    Ke(2*i  ,cu,:)=k21;
    Ke(2*i  ,cv,:)=k22;

    if j>i
      % Fill the lower block K_ji = K_ij^T:
      %   [ k11 k12 ; k21 k22 ]^T = [ k11 k21 ; k12 k22 ]
      Ke(2*j-1,2*i-1,:)=k11;
      Ke(2*j-1,2*i  ,:)=k21;
      Ke(2*j  ,2*i-1,:)=k12;
      Ke(2*j  ,2*i  ,:)=k22;
    end
  end
end

%% 5. Equivalent nodal forces
% Uniform body force (bx,by) is distributed equally to the 3 nodes:
%   fe = (A*t/3) * [bx by bx by bx by]'
% This is the same as integrating N'*b*t over the triangular area.
w   = A.*t/3;                           % N x 1 weight per node
fe = w .* [bx, by, bx, by, bx, by];    % N x 6, one row per element
%--------------------------end--------------------------------
