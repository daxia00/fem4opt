function [es,et] = plants(ex,ey,ep,D,ed)
%PLANTS Compute stresses and strains in a triangular constant-strain element.
%
%   [es,et] = PLANTS(ex,ey,ep,D,ed)
%
%   PLANTS computes the element stresses and strains for a triangular
%   constant-strain element (CST). The von Mises equivalent stress is
%   evaluated separately by VONMISES(es).
%
%   Inputs:
%       ex, ey - Node coordinates. 1x3 shared by all elements, or Nx3
%                with one row per element.
%       ep     - Element parameters. 1x2 [ptype t] shared, or Nx2 with
%                one row per element. ptype: 1 = plane stress,
%                2 = plane strain. t is not used by PLANTS.
%       D      - Constitutive matrix, 3x3, 4x4 or 6x6.
%       ed     - Nodad displacement matrix. Nx6 with one row per element,
%                or 1x6 for a single element; order [u1 v1 u2 v2 u3 v3].
%
%   Outputs:
%       es     - Element stresses. Nx3 when D is 3x3 (columns sigx, sigy,
%                tauxy); Nxsize(D,2) when D is 4x4/6x6.
%       et     - Element strains, same size as es. Shear is engineering
%                shear gamma_xy.
%
%   Notes:
%       This is a vectorized, teaching-oriented CST implementation.
%       With shape-function derivative numerators bi, ci:
%         eps_x    = (b1*u1 + b2*u2 + b3*u3)/(2A)
%         eps_y    = (c1*v1 + c2*v2 + c3*v3)/(2A)
%         gamma_xy = (c1*u1 + b1*v1 + ...)/(2A)
%         sigma    = D * eps
%
%       Performance details:
%        * No B matrix is built; strains are expanded from b_i and c_i.
%        * For 3x3 D without normal-shear coupling, stresses use explicit
%          component formulas instead of a matrix multiplication.
%        * For 4x4/6x6 D in plane stress, D is condensed first and only
%          the required sub-block is multiplied.
%        * Fully vectorized over all elements, no per-element loop.
%
%   See also PLANTE, PLANTB, VONMISES.
%
%   Last modified: GitHub Copilot  2026-12-30
%   Reviewed by  : Hying
%   Change log:
%       1. Rewritten for performance using explicit CST strain and stress
%          component formulas.
%       2. Supports batch inputs: ex, ey (1x3 or Nx3), ep (1x2 or Nx2),
%          and ed (Nx6, or 1x6 for a single element), one element per row.
%       3. Returns stress es and strain et only; von Mises was moved to
%          vonMises.m.
%       4. Expanded teaching comments for beginners.
%-------------------------------------------------------------

%% 1. Input organization
% Goal: after this section, ex, ey, ed and ep all have one row per element.
% A user may pass a single element (row vector) or many elements (matrix).
if isvector(ex);  ex=reshape(ex,1,[]);  end
if isvector(ey);  ey=reshape(ey,1,[]);  end
if size(ex,2)~=3 || size(ey,2)~=3
  error('plants: ex and ey must each have 3 columns, one per element node.');
end

if isvector(ed);  ed=reshape(ed,1,[]);  end
if size(ed,2)~=6
  error('plants: ed must have 6 columns in order [u1 v1 u2 v2 u3 v3].');
end

% The element count N is determined by the coordinate rows.
nex=size(ex,1);  ney=size(ey,1);  ned=size(ed,1);
N=max([nex,ney]);

% Shared coordinates (1 row) are expanded to N rows.
if nex==1 && N>1;  ex=repmat(ex,N,1);  end
if ney==1 && N>1;  ey=repmat(ey,N,1);  end
if ned~=N
  error('plants: ed must have one row per element (same row count as coordinates).');
end

if isvector(ep);  ep=reshape(ep,1,[]);  end
if size(ep,2)~=2 || (size(ep,1)~=1 && size(ep,1)~=N)
  error('plants: ep must be 1x2 (shared) or Nx2 (one row per element).');
end

% ptype selects plane stress (1) or plane strain (2).
% All elements in one call must share the same ptype.
ptype=ep(1,1);
if any(ep(:,1)~=ptype)
  error('plants: all elements must use the same ptype.');
end
if ptype~=1 && ptype~=2
  error('plants: ptype must be 1 (plane stress) or 2 (plane strain).');
end

if size(D,1)~=size(D,2) || size(D,2)<3
  error('plants: D must be a 3x3, 4x4 or 6x6 square matrix.');
end
colD=size(D,2);

%% 2. Element geometry
% For each element, the 3 nodes are numbered 1,2,3 counter-clockwise.
% Node coordinates: (x1,y1), (x2,y2), (x3,y3).
x1=ex(:,1);  x2=ex(:,2);  x3=ex(:,3);
y1=ey(:,1);  y2=ey(:,2);  y3=ey(:,3);

% 2A = signed area times 2.
% For counter-clockwise nodes dA > 0. Keep the sign: do not take abs(dA),
% otherwise the sign of B and A would be inconsistent.
dA=(x2-x1).*(y3-y1)-(x3-x1).*(y2-y1);   % dA = 2A

% Shape-function derivative numerators:
%   dN1/dx = b1/(2A),  dN1/dy = c1/(2A), and similarly for nodes 2 and 3.
% b and c are N x 3: column i belongs to node i, row e to element e.
b=[y2-y3, y3-y1, y1-y2];
c=[x3-x2, x1-x3, x2-x1];

%% 3. Element strain: direct expansion
% Nodal displacement order: [u1 v1 u2 v2 u3 v3], one row per element.
u1=ed(:,1);  v1=ed(:,2);
u2=ed(:,3);  v2=ed(:,4);
u3=ed(:,5);  v3=ed(:,6);

% In-plane strain (N x 3), columns [epsx epsy gamxy].
% These are the three rows of the B matrix:
%   eps_x    = (b1*u1 + b2*u2 + b3*u3)/(2A)
%   eps_y    = (c1*v1 + c2*v2 + c3*v3)/(2A)
%   gamma_xy = (c1*u1 + b1*v1 + c2*u2 + b2*v2 + c3*u3 + b3*v3)/(2A)
et_in=zeros(N,3);
et_in(:,1)=(b(:,1).*u1 + b(:,2).*u2 + b(:,3).*u3) ./ dA;
et_in(:,2)=(c(:,1).*v1 + c(:,2).*v2 + c(:,3).*v3) ./ dA;
et_in(:,3)=(c(:,1).*u1 + b(:,1).*v1 ...
          + c(:,2).*u2 + b(:,2).*v2 ...
          + c(:,3).*u3 + b(:,3).*v3) ./ dA;

%% 4. Element stress
idx=[1 2 4];

if colD==3
  % D is 3x3: use the explicit stress formula when there is no
  % normal-shear coupling (D13=D31=D23=D32=0).
  tol = 1e-12*max(abs(D(:)));
  if abs(D(1,3))<=tol && abs(D(3,1))<=tol && ...
     abs(D(2,3))<=tol && abs(D(3,2))<=tol

    % For isotropic D (plane stress/strain):
    %   [sx ; sy ; txy] = [D11 D12 0 ; D21 D22 0 ; 0 0 D33] * [ex ; ey ; gxy]
    % Written as three scalar component formulas to avoid a matrix multiply.
    d11=D(1,1);  d12=D(1,2);
    d21=D(2,1);  d22=D(2,2);
    d33=D(3,3);

    ex_=et_in(:,1);  ey_=et_in(:,2);  gxy=et_in(:,3);
    sx  = d11*ex_ + d12*ey_;
    sy  = d21*ex_ + d22*ey_;
    txy = d33*gxy;
    es  = [sx, sy, txy];
  else
    % General 3x3 D: sigma = D * eps, row by row for all elements.
    es = et_in * D.';
  end
  et = et_in;

else
  % D is 4x4 or 6x6: full 3D stress/strain vector is returned.
  if ptype==1
    % Plane stress: condense the full D into the 3x3 in-plane Dm.
    Cm=inv(D);
    Dm=inv(Cm(idx,idx));

    es_in = et_in * Dm.';          % N x 3 in-plane stress
    es    = zeros(N,colD);
    es(:,idx) = es_in;

    % Full strain (including eps_z) = full stress * Cm'.
    % Since the out-of-plane stress is zero, only Cm(idx,:) is needed.
    et = es_in * Cm(idx,:);
  else
    % Plane strain: eps_z=0, and the in-plane strain is et_in.
    et = zeros(N,colD);
    et(:,idx) = et_in;
    es = et * D.';
  end
end

%--------------------------end--------------------------------
