%% GLMALPHA_EFFTEST - Checks mode selection for computed and cached bases.
%
% Created by
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

classdef glmalpha_effTest < matlab.unittest.TestCase
    properties (Constant)
        Region = [10 0; 10 30; 45 30; 45 0; 10 0]
        L = 7
    end

    properties
        CacheFolder
    end

    methods (TestClassSetup)
        function isolateCaches(t)
            import matlab.unittest.fixtures.*
            originalIfiles = getenv('IFILES');
            folder = t.applyFixture(TemporaryFolderFixture).Folder;
            t.applyFixture(EnvironmentVariableFixture('IFILES', folder));
            mkdir(fullfile(folder, 'DLMB'));
            t.CacheFolder = fullfile(folder, 'GLMALPHA_EFF');
            dlmb(t.L);
            t.setWorkerIfiles(folder);
            t.addTeardown(@() t.setWorkerIfiles(originalIfiles));
        end
    end

    methods (TestMethodSetup)
        function resetBasisCache(t)
            if isfolder(t.CacheFolder)
                rmdir(t.CacheFolder, 's');
            end
        end
    end

    methods (Test)
        function omittedSelectionReturnsAllRotatedModes(t)
            % Omission and "all" agree for the default rotation.
            [G, V, N, K] = glmalpha_eff(t.Region, t.L, BeQuiet = true);
            t.verifySize(G, [64, 3]);
            t.verifySize(V, [1, 3]);
            t.verifySize(K, [3, 3]);
            t.verifyTrue(issorted(V, 'descend'));
            [g, v, n, k] = glmalpha_eff(t.Region, t.L, "all", BeQuiet = true);
            t.verifyEqual({g, v, n, k}, {G, V, N, K});
        end

        function freshSelectionSavesFullBasis(t)
            % Compare with the complete result of the same eigensolve.
            requests = {1, "Shannon", "all"};
            expectedCounts = [1, 2, 3];
            for iRequest = 1:numel(requests)
                [G, V, N, K] = glmalpha_eff(t.Region, t.L, requests{iRequest}, false, ...
                    ForceNew = true, BeQuiet = true);
                fullBasis = load(t.basisFile());
                t.assertSize(fullBasis.G, [64, 3]);
                t.assertEqual(round(fullBasis.N), 2);
                J = expectedCounts(iRequest);
                t.verifyEqual(G, fullBasis.G(:, 1:J));
                t.verifyEqual(V, fullBasis.V(1:J));
                t.verifyEqual(N, fullBasis.N);
                t.verifyEqual(K, fullBasis.K);
            end
        end

        function cachedSelectionPreservesSignsAndFullOutputs(t)
            % Reverse a cached sign to distinguish reuse from recomputation.
            [G, V, N, K] = glmalpha_eff(t.Region, t.L, BeQuiet = true);
            G(:, 1) = -G(:, 1);
            save(t.basisFile(), 'G', '-append');
            requests = {1, 'sHaNnOn', uint8(3), "ALL"};
            expectedCounts = [1, 2, 3, 3];
            for iRequest = 1:numel(requests)
                [g, v, n, k] = glmalpha_eff(t.Region, t.L, requests{iRequest}, BeQuiet = true);
                J = expectedCounts(iRequest);
                t.verifyEqual({g, v, n, k}, {G(:, 1:J), V(1:J), N, K});
            end
            [g, v, n, k] = glmalpha_eff(t.Region, t.L, BeQuiet = true);
            t.verifyEqual({g, v, n, k}, {G, V, N, K});
        end

        function smallShannonNumberRetainsOneMode(t)
            % A low threshold keeps several modes even though N rounds to zero.
            region = [10 0; 10 12; 22 12; 22 0; 10 0];
            args = {false, 'pcapConcThreshold', 0.01, 'BeQuiet', true};
            [g, v, n, k] = glmalpha_eff(region, t.L, "Shannon", args{:});
            t.assertLessThan(n, 0.5);
            [G, V, N, K] = glmalpha_eff(region, t.L, "all", args{:});
            t.assertGreaterThan(size(G, 2), 1);
            t.verifyEqual({g, v, n, k}, {G(:, 1), V(1), N, K});
        end

        function roundsUpWithoutSaving(t)
            % A non-integer N above 1.5 distinguishes rounding from flooring.
            region = [10 0; 10 30; 36 30; 36 0; 10 0];
            [G, V, N, K] = glmalpha_eff(region, t.L, "Shannon", false, ...
                pcapConcThreshold = 0.1, SaveData = false, BeQuiet = true);
            t.assertGreaterThan(N, 1.5);
            t.assertLessThan(N, 2);
            t.assertGreaterThan(size(K, 1), 2);
            t.verifySize(G, [64, 2]);
            t.verifySize(V, [1, 2]);
            t.verifyEmpty(dir(fullfile(t.CacheFolder, '*.mat')));
        end

        function shannonCountCannotExceedAvailableModes(t)
            % A high threshold leaves fewer modes than round(N).
            args = {false, 'pcapConcThreshold', 0.75, 'BeQuiet', true};
            [G, V, N, K] = glmalpha_eff(t.Region, t.L, "all", args{:});
            t.assertEqual(size(G, 2), 1);
            t.assertGreaterThan(round(N), size(G, 2));
            [g, v, n, k] = glmalpha_eff(t.Region, t.L, "Shannon", args{:});
            t.verifyEqual({g, v, n, k}, {G, V, N, K});
        end

        function excessiveCountFailsOnFreshAndCachedBases(t)
            % Four modes fit the harmonic dimension but exceed the reduced basis.
            request = @() glmalpha_eff(t.Region, t.L, 4, false, SaveData = false, BeQuiet = true);
            t.verifyError(request, 'slepian:glmalpha_eff:TooManyModes');
            t.verifyEmpty(dir(fullfile(t.CacheFolder, '*.mat')));
            glmalpha_eff(t.Region, t.L, "all", false, BeQuiet = true);
            t.verifyError(request, 'slepian:glmalpha_eff:TooManyModes');
        end

        function invalidRequestsFailBeforeCalculation(t)
            t.verifyInvalidRequests();
            t.verifyFalse(isfolder(t.CacheFolder));
            glmalpha_eff(t.Region, t.L, "all", false, BeQuiet = true);
            t.verifyInvalidRequests();
        end
    end

    methods (Access = private)
        function verifyInvalidRequests(t)
            for request = {NaN, "N", [], "", "other", 0, -1, 1.5, Inf, 1i, true, [1 2], ["all" "Shannon"]}
                t.verifyError(@() glmalpha_eff(t.Region, t.L, request{1}, false), ...
                    'slepian:glmalpha_eff:InvalidTruncation');
            end
        end

        function path = basisFile(t)
            files = dir(fullfile(t.CacheFolder, '*.mat'));
            t.assertNumElements(files, 1);
            path = fullfile(files.folder, files.name);
        end
    end

    methods (Static, Access = private)
        function setWorkerIfiles(folder)
            if isempty(which('gcp'))
                return
            end
            pool = gcp('nocreate');
            if isempty(pool) || isa(pool, 'parallel.ThreadPool')
                return
            end
            fetchOutputs(parfevalOnAll(pool, @setenv, 0, 'IFILES', folder));
        end
    end
end
