classdef interpolation
    methods (Static)
        function [Rec] = grid(b,Ba_EGM,La_EGM)
            Queue = zeros(9,4);
            d = @(a,b,c) acosd(sind(a(1))*sind(b)+cosd(a(1))*cosd(b)*cosd(c-a(2)));
            for n = 1 : size(Ba_EGM,1)
                del = d(b,Ba_EGM(n),La_EGM(n));
                Queue = sortrows(Queue, [1 4], {'descend', 'ascend'});
                if n <= 9
                    Queue(n,:) = [del,Ba_EGM(n),La_EGM(n),n];
                else
                    if Queue(1,1)>del
                        Queue(1,:) = [del,Ba_EGM(n),La_EGM(n),n];
                    end
                end
            end
            Queue = sortrows(Queue, [1,4] , 'ascend');
            
            Pivot = Queue(1,2:3);
            Opak = zeros(8,4); 
            
            for n = 1 : size(Ba_EGM,1)
                del = d(Pivot,Ba_EGM(n),La_EGM(n));
                Opak = sortrows(Opak, [1 4], {'descend', 'ascend'});
                if n <= 8
                    Opak(n,:) = [del,Ba_EGM(n),La_EGM(n),n];
                else
                    if Opak(1,1)>del && del ~=0
                        Opak(1,:) = [del,Ba_EGM(n),La_EGM(n),n];
                    end
                end
            end
            
            Queue = [Queue(1,:);Opak];
            Queue = sortrows(Queue, [2 3], 'ascend');
            
            A = [Queue(1:2,2:end);Queue(4:5,2:end)];
            A = interpolation.clock_sort(A);
            B = [Queue(2:3,2:end);Queue(5:6,2:end)];
            B = interpolation.clock_sort(B);
            C = [Queue(4:5,2:end);Queue(7:8,2:end)];
            C = interpolation.clock_sort(C);
            D = [Queue(5:6,2:end);Queue(8:9,2:end)];
            D = interpolation.clock_sort(D);
            
            [in_A, on_A] = inpolygon(b(1),b(2),A(:,1), A(:,2));
            [in_B, on_B] = inpolygon(b(1),b(2),B(:,1), B(:,2));
            [in_C, on_C] = inpolygon(b(1),b(2),C(:,1), C(:,2));
            
            if in_A || on_A
                Rec = A;
            elseif in_B || on_B
                Rec = B;
            elseif in_C || on_C
                Rec = C;
            else
                Rec = D;
            end
        end

        function [Bod] = inter(Rec,b)
            d = @(a,b,c) acosd(sind(a(1)).*sind(b)+cosd(a(1)).*cosd(b).*cosd(c-a(2)));
            del = 1./d(b,Rec(:,1),Rec(:,2));
            eb = del' * Rec(:,4) / sum(del);
            nb = del' * Rec(:,5) / sum(del);
            Nb = del' * Rec(:,6) / sum(del);
            Ndg = del'* Rec(:,7) / sum(del);
            Bod = [b, eb, nb,Nb,Ndg];
        end

        function [] = plot_rec(Rec,b,Ba_EGM,La_EGM,n)
            figure(n)
            scatter(b(:,1),b(:,2),'r','x')
            hold on
            scatter(Ba_EGM,La_EGM,'k','x')
            scatter(Rec(:,1),Rec(:,2),'b','x')
            hold off
        end
        function [A] = clock_sort(A)
            x_rect = A(:,1);
            y_rect = A(:,2);
            x_centroid = mean(x_rect);
            y_centroid = mean(y_rect);
            
            % Compute angles of each point relative to the centroid
            angles = atan2(y_rect - y_centroid, x_rect - x_centroid);
            
            % Sort the points by angle (clockwise)
            [~, sort_idx] = sort(angles);
            x_sorted = x_rect(sort_idx);
            y_sorted = y_rect(sort_idx);
            if size(A,2)<3
                A = [x_sorted,y_sorted];
            else
                ind = A(sort_idx,3);
                A = [x_sorted,y_sorted,ind];
            end
        end
    end
end