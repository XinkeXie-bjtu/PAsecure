% Generate locations in a fresh file without replacing the published input.
root = fileparts(mfilename('fullpath'));
folder = fullfile(root, 'data', 'in');
if ~isfolder(folder)
    mkdir(folder);
end
stream = RandStream('mt19937ar', 'Seed', 2);
count = 1000;
K = 2;
D = 10;
psi_b_set = zeros(count, K, 3);
psi_eve_set = zeros(count, 3);
for i = 1:count
    coords = D * (2 * rand(stream, 2, K + 1) - 1);
    psi_b_set(i, :, 1:2) = reshape(coords(:, 1:K).', 1, K, 2);
    psi_eve_set(i, 1:2) = coords(:, end).';
end
outputFile = [tempname(folder), '.mat'];
save(outputFile, 'psi_b_set', 'psi_eve_set');
fprintf('Saved %s\n', outputFile);
