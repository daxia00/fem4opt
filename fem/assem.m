function A_new = assem(edof,A,Ae)
% A=assem(edof,A,Ae)
%-------------------------------------------------------------
% PURPOSE
%  Assemble element matrices or vectors Ae into the global
%  array A according to the topology matrix edof.
%
% INPUT:
%   edof:      dof topology matrix, one row per element
%     A :      the global array, either
%              n x n : a square matrix (stiffness, mass, ...), or
%              n x 1 : a column vector (force, ...)
%     Ae:      element array, either
%              ndof x ndof           : one matrix used for all elements, or
%              num_elems*ndof x ndof : one ndof x ndof block per element,
%                                      stacked in edof order, or
%              ndof x ndof x num_elems : one page per element
%              or, when A is a column vector:
%              ndof x 1              : one vector used for all elements,
%              num_elems*ndof x 1 or
%              ndof x num_elems      : one vector per element, element by
%                                      element, in edof order, or
%              ndof x 1 x num_elems  : one page per element
%
% OUTPUT:
%   A :        the new global array
%-------------------------------------------------------------

% LAST MODIFIED: GitHub Copilot  2026-12-31
% REVIEWED BY  : Hying
% Change Log (relative to the 2026-11-13 version):
% 1. The interface is changed to A=assem(edof,A,Ae). The force arguments
%    f and fe are removed, so the function purely assembles element
%    contributions into a global matrix or vector.
% 2. The kind of assembly is detected from the shape of A: a square matrix
%    is assembled as a matrix, a column vector as a vector.
% 3. The stacked element layouts, the input checks and the vectorized
%    sparse accumulation of the previous version are kept.
% 4. Ae may also be given with one page per element:
%    ndof x ndof x num_elems for matrices and ndof x 1 x num_elems for
%    vectors.
%-------------------------------------------------------------

%% Identify input information
num_elems = size(edof,1);           % number of elements to assemble
ndof      = size(edof,2);           % number of dofs per element
[A_rows,A_cols] = size(A);

row_dof = reshape(edof.',[],1);     % num_elems*ndof x 1, element by element

if A_rows == A_cols
    %% Assemble global matrix (K, M, ...)
    if ndims(Ae) == 3
        if ~isequal(size(Ae),[ndof,ndof,num_elems])
            error(['A 3-D element matrix Ae must be ' ...
                   'ndof x ndof x num_elems (%d x %d x %d).'], ...
                   ndof,ndof,num_elems);
        end
        % put the blocks of the pages one below another in edof order
        Ae = reshape(permute(Ae,[1 3 2]),num_elems*ndof,ndof);
    else
        [num_Ae_rows,num_Ae_cols] = size(Ae);
        if num_Ae_cols ~= ndof
            error(['The element matrix Ae must have %d columns to match ' ...
                   'edof, but has %d.'],ndof,num_Ae_cols);
        end
        if num_Ae_rows == num_elems*ndof
            % stacked layout, one block per element, nothing to do
        elseif num_Ae_rows == ndof
            % one matrix for all elements
            Ae = repmat(Ae,num_elems,1);
        else
            error(['The element matrix Ae must have %d rows ' ...
                   '(num_elems*ndof) or %d rows (ndof), but has %d.'], ...
                   num_elems*ndof,ndof,num_Ae_rows);
        end
    end

    % Row (e-1)*ndof+i of Ae belongs to local dof i of element e, i.e. to
    % the global dof edof(e,i); column j is the global dof edof(e,j).
    iA = repmat(row_dof,1,ndof);
    jA = repelem(edof,ndof,1);

    % Duplicate entries are summed by sparse.
    A_new = A + sparse(iA,jA,Ae,A_rows,A_cols);
elseif A_cols == 1
    %% Assemble global column vector (f, ...)
    if ndims(Ae) == 3
        if ~isequal(size(Ae),[ndof,1,num_elems])
            error(['A 3-D element vector Ae must be ' ...
                   'ndof x 1 x num_elems (%d x 1 x %d).'], ...
                   ndof,num_elems);
        end
        % one value per element, element by element
        Ae = reshape(Ae,num_elems*ndof,1);
    else
        Ae = Ae(:);
        if numel(Ae) == ndof
            Ae = repmat(Ae,num_elems,1);    % common element vector
        elseif numel(Ae) ~= num_elems*ndof
            error(['The element vector Ae must have %d or %d entries, ' ...
                   'but has %d.'],num_elems*ndof,ndof,numel(Ae));
        end
    end
    A_new = A + sparse(row_dof,1,Ae,A_rows,1);
else
    error('The global array A must be a square matrix or a column vector.');
end
end