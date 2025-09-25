classdef datareader
    
    methods (Static)
        function [gridData,metadata] = read_EGM96(filename)
            fid = fopen(filename, 'r');

            % Initialize metadata variables
            minLatitude = NaN;
            maxLatitude = NaN;
            intervalLatitude = NaN;
            minLongitude = NaN;
            maxLongitude = NaN;
            intervalLongitude = NaN;
            numGridlinesLatitude = NaN;
            numGridlinesLongitude = NaN;
            totalGridpoints = NaN;
            
            gridData = [];
            
            dataStart = false;
            
            while ~feof(fid)
                line = fgetl(fid);
                
                if ~dataStart
                    if contains(line, 'MINIMUM LATITUDE')
                        minLatitude = str2double(regexp(line, '\d+\.?\d*', 'match'));
                    elseif contains(line, 'MAXIMUM LATITUDE')
                        maxLatitude = str2double(regexp(line, '\d+\.?\d*', 'match'));
                    elseif contains(line, 'INTERVAL IN LATITUDE')
                        intervalLatitude = str2double(regexp(line, '\d+\.?\d*', 'match'));
                    elseif contains(line, 'MINIMUM LONGITUDE')
                        minLongitude = str2double(regexp(line, '\d+\.?\d*', 'match'));
                    elseif contains(line, 'MAXIMUM LONGITUDE')
                        maxLongitude = str2double(regexp(line, '\d+\.?\d*', 'match'));
                    elseif contains(line, 'INTERVAL IN LONGITUDE')
                        intervalLongitude = str2double(regexp(line, '\d+\.?\d*', 'match'));
                    elseif contains(line, 'NUMBER OF GRIDLINES IN LATITUDE')
                        numGridlinesLatitude = str2double(regexp(line, '\d+\.?\d*', 'match'));
                    elseif contains(line, 'NUMBER OF GRIDLINES IN LONGITUDE')
                        numGridlinesLongitude = str2double(regexp(line, '\d+\.?\d*', 'match'));
                    elseif contains(line, 'TOTAL NUMBER OF GRIDPOINTS')
                        totalGridpoints = str2double(regexp(line, '\d+\.?\d*', 'match'));
                    end
                end
                
                if contains(line, 'TOTAL NUMBER OF GRIDPOINTS')
                    for i = 1:2
                        fgetl(fid);
                    end
                    dataStart = true;
                    continue;
                end
            
                if dataStart
                    numericLine = sscanf(line, '%f');
                    if ~isempty(numericLine)
                        gridData = [gridData; numericLine'];
                    end
                end
            end
            
            fclose(fid);
            metadata=table(minLatitude,maxLatitude,intervalLatitude,minLongitude,maxLongitude,intervalLongitude,numGridlinesLatitude,numGridlinesLongitude,totalGridpoints);
        end


        function gridData = read_tihove_body(filename)
            gridData = [];
            fid = fopen(filename, 'r');
            while ~feof(fid)
                line = fgetl(fid);
                numericLine = sscanf(line, '%f');
                if ~isempty(numericLine)
                   gridData = [gridData; numericLine'];
                end
            end
            fclose(fid);
        end
    end
end
