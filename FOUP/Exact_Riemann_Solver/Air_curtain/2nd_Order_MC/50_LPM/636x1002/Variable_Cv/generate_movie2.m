function generate_movie2()

    NO_RESULTS = 150;

    f = figure('Visible', 'off');

    v = VideoWriter('Velocity_Streamlines_with_Wafers_75s.avi');
    v.FrameRate = 10;
    v.Quality = 100;
    open(v);

    % --- 網格參數設定（等 2 倍網格跑完，把這裡改成 768 和 1240 即可） ---
    NX = 636;
    NY = 1002;

    % 預先建立純灰色底圖（RGB = [0.7 0.7 0.7]，不受任何 colormap 影響）
    gray_img = 0.7 * ones(NY, NX, 3);

    for i = 1:NO_RESULTS
        frame_idx = i - 1;
        filename = sprintf('Results_frame_%03d.txt', frame_idx);

        if ~isfile(filename)
            fprintf('找不到檔案 %s，跳過...\n', filename);
            continue;
        end

        A = load(filename);

        X_mat = reshape(A(:, 1), NY, NX);
        Y_mat = reshape(A(:, 2), NY, NX);
        U_mat = reshape(A(:, 4), NY, NX);
        V_mat = reshape(A(:, 5), NY, NX);
        B_mat = reshape(A(:, 10), NY, NX); % 直接讀取第 10 欄 d_B

        % 判斷實體障礙物（用 > 0.5 比 == 1.0 更不怕浮點數微小誤差）
        solid_mask = (B_mat > 0.5);

        % 實體內速度設成 NaN，讓流線撞牆就俐落收尾、不亂鑽進晶圓
        U_mat(solid_mask) = NaN;
        V_mat(solid_mask) = NaN;

        cla;
        streamslice(X_mat, Y_mat, U_mat, V_mat, 1.5);
        hold on;

        % 用單張帶透明度的影像一次覆蓋所有牆壁與晶圓（取代 6 萬次 rectangle）
        image([X_mat(1, 1), X_mat(1, end)], ...
              [Y_mat(1, 1), Y_mat(end, 1)], ...
              gray_img, 'AlphaData', double(solid_mask));
        set(gca, 'YDir', 'normal'); % 防止 image 預設把 Y 軸上下顛倒

        hold off;

        axis equal;
        axis([0 1.059 0 1.67]);
        xticks(0.1:0.1:1.059);
        yticks(0.1:0.1:1.67);
        xlabel('X (m)');
        ylabel('Y (m)');
        title(sprintf('FOUP Velocity Streamlines between 0s ~ 75s (Frame %d)', frame_idx));
        box on;
        set(gca, 'Layer', 'top'); % 讓黑框與刻度保持在最上層不被灰牆蓋住

        writeVideo(v, getframe(f));

        fprintf('已成功繪製並截圖: Frame %d\n', frame_idx);
    end

    f.Visible = 'on';
    close(v);
    disp('影片輸出大功告成！');

end