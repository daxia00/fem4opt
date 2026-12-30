function [B,dA,A]=plantb(ex,ey)
%PLANTB Compute strain-displacement matrix for a triangular CST element.
%
%   B = PLANTB(ex,ey)
%   [B,dA,A] = PLANTB(ex,ey)
%
%   PLANTB computes the strain-displacement matrix B for a triangular
%   constant-strain element (CST). It also returns dA = 2A and the signed
%   element area A.
%
%   Inputs:
%       ex, ey - Node coordinates. 1x3 shared by all elements, or Nx3
%                with one row per element.
%
%   Outputs:
%       B      - Strain-displacement matrix:
%                  3x6 for one element;
%                  3x6xN for N elements, with B(:,:,e) for element e.
%                The third dimension is a page dimension, so PAGEMTIMES
%                can be applied directly.
%       dA     - Signed 2A, scalar for one element or Nx1.
%       A      - Signed element area, scalar for one element or Nx1.
%
%   Notes:
%       For node coordinates (x1,y1), (x2,y2), (x3,y3):
%
%            1    [ b1  0  b2  0  b3  0 ]
%        B = ---  [ 0  c1   0  c2   0  c3 ]
%           2A   [ c1  b1  c2  b2  c3  b3 ]
%
%       where
%         2A = (x2-x1)*(y3-y1) - (x3-x1)*(y2-y1)
%         b1 = y2-y3,  b2 = y3-y1,  b3 = y1-y2
%         c1 = x3-x2,  c2 = x1-x3,  c3 = x2-x1
%
%       and eps = B*u^e with u^e = [u1 v1 u2 v2 u3 v3]',
%       eps = [eps_x eps_y gamma_xy]'.
%
%       Node numbering 1,2,3 counter-clockwise gives dA > 0. Keep the
%       sign of dA; do not take abs(dA). B depends only on geometry, not
%       on displacement, D, thickness or ptype. The computation is fully
%       vectorized over all elements.
%
%   See also PLANTE, PLANTS.
%
%   Last modified: GitHub Copilot  2026-12-30
%   Reviewed by  : Hying
%   Change log:
%       1. New function: computes the CST strain-displacement matrix B.
%       2. Supports batch inputs: ex, ey (1x3 or Nx3), one element per row.
%       3. Returns B (3x6 or 3x6xN), dA = 2A and A.
%-------------------------------------------------------------

%% 1. Input organization
% Goal: after this section, ex and ey both have one row per element.
if isvector(ex);  ex=reshape(ex,1,[]);  end
if isvector(ey);  ey=reshape(ey,1,[]);  end

if size(ex,2)~=3 || size(ey,2)~=3
  error('plantb: ex and ey must each have 3 columns, one per element node.');
end

nex=size(ex,1);  ney=size(ey,1);
if nex~=1 && ney~=1 && nex~=ney
  error('plantb: ex and ey must have the same number of rows, or one of them must have 1 shared row.');
end

N=max(nex,ney);                 % number of elements

% Expand shared coordinates (1 row) to N rows.
if nex==1 && N>1;  ex=repmat(ex,N,1);  end
if ney==1 && N>1;  ey=repmat(ey,N,1);  end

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

%% 3. Assemble B for all elements: 3 x 6 x N
% B has one 3x6 page per element: B(:,:,e) is the B matrix of element e.
%   row 1 : eps_x
%   row 2 : eps_y
%   row 3 : gamma_xy (engineering shear strain)
B=zeros(3,6,N);

% Row 1: eps_x = (b1*u1 + b2*u2 + b3*u3)/(2A)
B(1,1,:)=b(:,1);
B(1,3,:)=b(:,2);
B(1,5,:)=b(:,3);

% Row 2: eps_y = (c1*v1 + c2*v2 + c3*v3)/(2A)
B(2,2,:)=c(:,1);
B(2,4,:)=c(:,2);
B(2,6,:)=c(:,3);

% Row 3: gamma_xy = (c1*u1 + b1*v1 + ...)/(2A)
B(3,1,:)=c(:,1);
B(3,2,:)=b(:,1);
B(3,3,:)=c(:,2);
B(3,4,:)=b(:,2);
B(3,5,:)=c(:,3);
B(3,6,:)=b(:,3);

% Divide by 2A = dA (each element uses its own dA).
B=B ./ reshape(dA,1,1,N);

%% 4. Output shape for a single element
% For N = 1, return the plain 3x6 matrix so callers can use B*u directly.
if N==1
  B=B(:,:,1);
  dA=dA(1);
  A=A(1);
end
%--------------------------end--------------------------------
