function run_matlab(out, config, quick)
% RUN_MATLAB  Measure the workloads generated from benchmark/cases.toml.
arguments
    out (1,:) char
    config (1,:) char {mustBeMember(config, {'single','default'})}
    quick (1,1) logical = false
end
source = getenv('CHEBFUN_MATLAB_PATH');
assert(isfile(fullfile(source,'@chebfun','chebfun.m')), ...
    'Set CHEBFUN_MATLAB_PATH to the MATLAB Chebfun checkout.');
addpath(source);
if strcmp(config,'single')
    assert(maxNumCompThreads == 1, 'Launch MATLAB with -singleCompThread.');
end
warning('off','CHEBFUN:CHEBFUN:remez');
if ~isfolder(out)
    mkdir(out);
end

mode = 'full';
if quick
    mode = 'quick';
end
[cases, digest, policies] = benchmark_cases();
sampling = policies.(mode);
metadata = open_output(fullfile(out,'matlab_metadata.tsv'));
metadata_cleanup = onCleanup(@() fclose(metadata));
write_row(metadata, 'key', 'value');
write_row(metadata, 'configuration', config);
write_row(metadata, 'mode', mode);
write_row(metadata, 'utc', char(datetime('now','TimeZone','UTC', ...
    'Format',"yyyy-MM-dd'T'HH:mm:ss'Z'")));
write_row(metadata, 'hostname', command_text('hostname'));
write_row(metadata, 'cpu_model', command_text('lscpu | sed -n "s/^Model name: *//p"'));
core_map = command_text('lscpu -bp=SOCKET,CORE');
core_map = regexp(core_map, '^\d+,\d+$', 'match', 'lineanchors');
physical = 'unavailable';
if ~isempty(core_map)
    physical = numel(unique(core_map));
end
write_row(metadata, 'physical_cores', physical);
write_row(metadata, 'logical_cpus', command_text('getconf _NPROCESSORS_ONLN'));
write_row(metadata, 'version', version);
write_row(metadata, 'blas_version', version('-blas'));
write_row(metadata, 'fftw_version', version('-fftw'));
write_row(metadata, 'fftw_planner', fftw('planner'));
write_row(metadata, 'max_computational_threads', maxNumCompThreads);
fftw_threads = 'automatic (MATLAB default)';
if strcmp(config,'single')
    fftw_threads = '1 (-singleCompThread)';
end
write_row(metadata, 'fftw_threads', fftw_threads);
write_row(metadata, 'OPENBLAS_NUM_THREADS', getenv('OPENBLAS_NUM_THREADS'));
write_row(metadata, 'chebfun_path', source);
write_row(metadata, 'chebfun_git_revision', checkout_revision(source));
write_row(metadata, 'cases_sha256', digest);
write_row(metadata, 'min_samples', sampling.min_samples);
write_row(metadata, 'max_samples', sampling.max_samples);
write_row(metadata, 'sampling_budget_s', sampling.seconds);
clear metadata_cleanup

fid = open_output(fullfile(out,'matlab.tsv'));
cleanup = onCleanup(@() fclose(fid));
write_row(fid, 'id','area','status','first_s','median_s','minimum_s', ...
    'samples','allocs','bytes','shape','real','imag','coefficients','error');
errors = 0;
for k = 1:size(cases,1)
    id = cases{k,1};
    area = cases{k,2};
    first = '';
    try
        factory = cases{k,4};
        [work, probe] = factory();
        timer = tic;
        result = work();
        first = toc(timer);
        kind = cases{k,3};
        [shape, values] = fingerprint(result, kind, probe);
        coefficients = '';
        if strcmp(kind, 'line_domain')
            coefficients = length(result);
        end
        assert(all(isfinite(values(:))), 'Nonfinite fingerprint.');
        [med, best, samples] = measure_warmed(work, sampling);
        write_row(fid, id, area, 'ok', first, med, best, samples, '', '', ...
            number_list(shape), number_list(real(values)), number_list(imag(values)), coefficients, '');
        fprintf('MATLAB %s\n', id);
    catch err
        message = getReport(err, 'basic', 'hyperlinks', 'off');
        write_row(fid, id, area, 'error', first, '', '', '', '', '', '', '', '', '', message);
        fprintf(2, 'MATLAB %s: %s\n', id, message);
        errors = errors + 1;
    end
end
fprintf('MATLAB: %d passed, %d errors\n', size(cases,1)-errors, errors);
assert(errors == 0, '%d MATLAB cases failed. See matlab.tsv.', errors);
end

function [med, best, samples] = measure_warmed(work, sampling)
% One call with one output per sample, the same as the BenchmarkTools trial.
times = zeros(sampling.max_samples,1);
budget = tic;
for samples = 1:numel(times)
    timer = tic;
    result = work();
    times(samples) = toc(timer);
    if toc(budget) >= sampling.seconds
        break
    end
end
times = times(1:samples);
med = median(times);
best = min(times);
end

function [shape, values] = fingerprint(r, mode, probe)
x = -.625; y = .125; z = .6875;
switch mode
    case 'custom'
        [shape, values] = probe(r);
    case {'line','line_domain'}
        if strcmp(mode, 'line')
            shape = length(r);
        else
            shape = numel(domain(r)) - 1;
        end
        % Shift off the breakpoints of the prescribed 64-, 128- and 256-piece grids.
        offset = 1/256;
        values = [r(x + offset); r(y + offset); r(z + offset)];
    case {'surface','disk'}
        shape = rank(r);
        values = [r(x,y); r(y,z); r(z,x)];
    case 'sphere'
        shape = rank(r);
        values = [r(x,z); r(y,1.25); r(z,2)];
    case 'volume'
        [a,b,c] = rank(r);
        shape = [a,b,c];
        values = [r(x,y,z); r(y,z,x); r(z,x,y)];
    case 'ball'
        shape = size(r);
        values = [r(x,y,z); r(y,z,x); r(z,x,y)];
    case 'quad'
        nodes = r{1}; weights = r{2};
        n = numel(nodes);
        i = [1, 1+floor((n-1)/4), floor((n+1)/2), n];
        shape = [n,numel(weights)];
        values = [reshape(nodes(i),[],1); reshape(weights(i),[],1); sum(weights)];
    case 'array'
        n = numel(r);
        assert(n > 0, 'Empty result.');
        shape = size(r);
        values = r([1, 1+floor((n-1)/4), floor((n+1)/2), n]);
        if n == 1
            values = r;
        end
    otherwise
        error('Unknown fingerprint mode: %s', mode);
end
end

function value = command_text(command)
[status, output] = system(['LC_ALL=C ', command]);
value = strtrim(output);
if status ~= 0 || isempty(value)
    value = 'unavailable';
end
end

function revision = checkout_revision(path)
git_entry = fullfile(path, '.git');
revision = 'unavailable';
if isfolder(git_entry) || isfile(git_entry)
    quote = char(39);
    quoted_path = [quote, strrep(path, quote, [quote, '"', quote, '"', quote]), quote];
    revision = command_text(['git -C ', quoted_path, ' rev-parse --verify HEAD 2>/dev/null']);
end
end

function fid = open_output(path)
[fid, message] = fopen(path, 'w');
assert(fid >= 0, 'Could not open %s: %s', path, message);
end

function output = number_list(values)
if isempty(values)
    output = '';
else
    output = sprintf('%.17g,', full(values(:)));
    output(end) = [];
end
end

function write_row(fid, varargin)
cells = varargin;
for k = 1:numel(cells)
    if isnumeric(cells{k})
        cells{k} = sprintf('%.17g', cells{k});
    end
    cells{k} = regexprep(cells{k}, '[\t\r\n]+', ' ');
end
fprintf(fid, '%s\n', strjoin(cells, char(9)));
end
