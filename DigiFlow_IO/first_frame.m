function num = first_frame(fname_base, wildcrd)
% FIRST_OUTPUT     Find the first DigiFlow output in the working directory
%
%  Usage:
%    num = first_output()
%    num = first_output('rho')
%
%  Inputs:
%    - one optional argument. A string of the field name to use
%
%  Outputs:
%    'num' - the number of the first output
%
%  David Deepwell, 2016
% adapted for DigiFlow by Sam Hartharn-Evans 2026

% use the field to find the smallest output number
files = dir(strrep(fname_base, wildcrd, '*'));

nfiles = length(files);

% find all extensions
outputs = zeros(1,nfiles);
for ii = 1:nfiles
    filename = files(ii).name;
    dot_num = split(filename, {'.', '_'});
    ext_num = str2num(dot_num{numel(dot_num)-1});
    if isempty(ext_num)
        outputs(ii) = NaN;
    else
        outputs(ii) = ext_num;
    end
end
num = min(outputs);
end
