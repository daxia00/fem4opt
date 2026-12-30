function [vm,P] = vonMises(es)
%VONMISES Compute von Mises equivalent stress from element stresses.
%
%   VM = VONMISES(ES)
%   [VM,P] = VONMISES(ES)
%
%   VONMISES computes the von Mises equivalent stress from an element
%   stress matrix. With two outputs it also returns the quadratic-form
%   matrix P such that VM.^2 = sigma' * P * sigma.
%
%   Inputs:
%       es     - Element stress matrix, Nx3, Nx4 or Nx6, one row per
%                element or stress point:
%                  Nx3: [sigx sigy tauxy]                  (plane stress)
%                  Nx4: [sigx sigy sigz tauxy]             (plane strain)
%                  Nx6: [sigx sigy sigz tauxy sigyz sigxz] (3D, CALFEM)
%
%   Outputs:
%       vm     - Nx1 von Mises equivalent stress.
%       P      - Quadratic-form matrix with the same column order as es:
%                3x3 for Nx3, 4x4 for Nx4, 6x6 for Nx6.
%
%   Notes:
%       This is a post-processing function independent of the element
%       type and of the constitutive matrix D.
%
%       Nx3: vm^2 = sx^2 - sx*sy + sy^2 + 3*txy^2
%            P = [1 -0.5 0; -0.5 1 0; 0 0 3]
%
%       Nx4: vm^2 = 0.5*((sx-sy)^2 + (sy-sz)^2 + (sz-sx)^2) + 3*txy^2
%            P = [1 -0.5 -0.5 0; -0.5 1 -0.5 0; -0.5 -0.5 1 0; 0 0 0 3]
%
%       Nx6: vm^2 = 0.5*((sx-sy)^2 + (sy-sz)^2 + (sz-sx)^2)
%                   + 3*(txy^2 + tyz^2 + tzx^2)
%            P is block diagonal: 3x3 normal-stress block and 3*eye(3).
%
%   See also PLANTS, PLANTE.
%
%   Last modified: GitHub Copilot  2026-12-30
%   Reviewed by  : Hying
%   Change log:
%       1. New function: computes von Mises equivalent stress and the
%          quadratic-form matrix P.
%       2. Supports 2D (Nx3) and 3D/plane strain (Nx4 or Nx6) stress
%          matrices, one row per element.
%-------------------------------------------------------------

% Check the number of stress components.
if size(es,2) == 3
  % 2D plane stress: es = [sigx sigy tauxy]
  sx  = es(:,1);
  sy  = es(:,2);
  txy = es(:,3);

  % vm^2 = sx^2 - sx*sy + sy^2 + 3*txy^2
  vm = sqrt(sx.^2 - sx.*sy + sy.^2 + 3*txy.^2);

  % Quadratic-form matrix P: vm^2 = es * P * es'
  P = [ 1   -0.5  0;
       -0.5   1   0;
        0     0   3];
elseif size(es,2) == 4
  % 2D plane strain layout: [sigx sigy sigz tauxy]
  sx  = es(:,1);
  sy  = es(:,2);
  sz  = es(:,3);
  txy = es(:,4);

  % vm^2 = 0.5*((sx-sy)^2 + (sy-sz)^2 + (sz-sx)^2) + 3*txy^2
  vm = sqrt(0.5*((sx-sy).^2 + (sy-sz).^2 + (sz-sx).^2) + 3*txy.^2);

  % Quadratic-form matrix P for [sigx sigy sigz tauxy].
  P = [ 1   -0.5 -0.5  0;
       -0.5   1   -0.5  0;
       -0.5  -0.5   1    0;
        0     0     0    3];
elseif size(es,2) == 6
  % Full 3D layout (CALFEM convention):
  %   columns [sigx sigy sigz tauxy sigyz sigxz]
  sx  = es(:,1);
  sy  = es(:,2);
  sz  = es(:,3);
  txy = es(:,4);
  tyz = es(:,5);
  tzx = es(:,6);

  % vm^2 = 0.5*((sx-sy)^2 + (sy-sz)^2 + (sz-sx)^2)
  %        + 3*(txy^2 + tyz^2 + tzx^2)
  vm = sqrt(0.5*((sx-sy).^2 + (sy-sz).^2 + (sz-sx).^2) ...
            + 3*(txy.^2 + tyz.^2 + tzx.^2));

  % Quadratic-form matrix P for [sigx sigy sigz tauxy sigyz sigxz]:
  %   normal-stress block 3x3, shear block 3*eye(3).
  P = [ 1   -0.5 -0.5  0  0  0;
       -0.5   1   -0.5  0  0  0;
       -0.5  -0.5   1    0  0  0;
        0     0     0    3  0  0;
        0     0     0    0  3  0;
        0     0     0    0  0  3];
else
  error('vonMises: es must have 3, 4 or 6 columns.');
end
%--------------------------end--------------------------------
