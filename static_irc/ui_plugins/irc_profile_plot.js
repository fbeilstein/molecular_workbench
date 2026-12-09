export function renderEnergyProfile(canvas, trajectory, currentIdx, onPointClick) {
    if (!canvas || !trajectory || !trajectory.frames || trajectory.frames.length === 0) return;
    if (canvas.parentElement && canvas.parentElement.clientWidth > 0) {
        const parentW = canvas.parentElement.clientWidth;
        if (canvas.width !== parentW) {
            canvas.width = parentW;
        }
    }
    const ctx = canvas.getContext('2d');
    const w = canvas.width;
    const h = canvas.height;
    ctx.clearRect(0, 0, w, h);

    const padLeft = 45;
    const padRight = 20;
    const padTop = 20;
    const padBottom = 30;
    const plotW = w - padLeft - padRight;
    const plotH = h - padTop - padBottom;

    const frames = trajectory.frames;
    const nFrames = frames.length;
    const s_vals = frames.map((f, i) => f.s_arc !== undefined ? f.s_arc : (f.step !== undefined ? f.step : i));
    const e_vals = frames.map(f => f.rel_energy_kcal !== undefined ? f.rel_energy_kcal : (f.energy_kcal !== undefined ? f.energy_kcal : 0.0));

    const minS = Math.min(...s_vals);
    const maxS = Math.max(...s_vals);
    const minE = Math.min(...e_vals, 0);
    const maxE = Math.max(...e_vals, 0);
    const rangeE = (maxE - minE) || 1.0;

    // Uniform horizontal spacing by frame index prevents heavy-fragment Approach/Departure arms
    // from squishing light-atom (H-transfer) chemical IRC segments into a 2-pixel vertical cliff.
    const toXIdx = idx => padLeft + (nFrames > 1 ? (idx / (nFrames - 1)) * plotW : 0);
    const toY = e => padTop + plotH - ((e - minE) / rangeE) * plotH;

    // Grid lines & Axes
    ctx.strokeStyle = '#e2e8f0';
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(padLeft, padTop);
    ctx.lineTo(padLeft, padTop + plotH);
    ctx.lineTo(padLeft + plotW, padTop + plotH);
    ctx.stroke();

    // Zero energy line
    const y0 = toY(0);
    ctx.strokeStyle = '#cbd5e1';
    ctx.setLineDash([4, 4]);
    ctx.beginPath();
    ctx.moveTo(padLeft, y0);
    ctx.lineTo(padLeft + plotW, y0);
    ctx.stroke();
    ctx.setLineDash([]);

    // Asymptotic Approach & Departure boundaries if present
    const asympCount = trajectory.asymp_r_count || 0;
    const departCount = trajectory.asymp_p_count || 0;
    if (asympCount > 0 && asympCount < nFrames) {
        const ax = toXIdx(asympCount);
        ctx.strokeStyle = 'rgba(148, 163, 184, 0.4)';
        ctx.setLineDash([2, 2]);
        ctx.beginPath();
        ctx.moveTo(ax, padTop);
        ctx.lineTo(ax, padTop + plotH);
        ctx.stroke();
        ctx.setLineDash([]);

        ctx.fillStyle = '#94a3b8';
        ctx.font = '9px sans-serif';
        ctx.fillText('Approach', padLeft + 6, padTop + 12);
        ctx.fillText('Chemical IRC', ax + 6, padTop + 12);
    }
    if (departCount > 0 && departCount < nFrames) {
        const departStart = nFrames - 1 - departCount;
        if (departStart > asympCount) {
            const dx = toXIdx(departStart);
            ctx.strokeStyle = 'rgba(148, 163, 184, 0.4)';
            ctx.setLineDash([2, 2]);
            ctx.beginPath();
            ctx.moveTo(dx, padTop);
            ctx.lineTo(dx, padTop + plotH);
            ctx.stroke();
            ctx.setLineDash([]);

            ctx.fillStyle = '#94a3b8';
            ctx.font = '9px sans-serif';
            ctx.fillText('Departure', dx + 6, padTop + 12);
        }
    }

    // Curve
    ctx.strokeStyle = '#4f6ef7';
    ctx.lineWidth = 2.5;
    ctx.beginPath();
    frames.forEach((f, idx) => {
        const e = f.rel_energy_kcal !== undefined ? f.rel_energy_kcal : (f.energy_kcal !== undefined ? f.energy_kcal : 0.0);
        const x = toXIdx(idx);
        const y = toY(e);
        if (idx === 0) ctx.moveTo(x, y);
        else ctx.lineTo(x, y);
    });
    ctx.stroke();

    const tsIndices = new Set(
        trajectory.step_boundaries && trajectory.step_boundaries.length > 0
            ? trajectory.step_boundaries
                .filter(b => !b.is_barrierless && b.ts_frame !== null && b.ts_frame !== undefined)
                .map(b => b.ts_frame)
            : (!trajectory.is_barrierless && trajectory.ts_frame_index !== null && trajectory.ts_frame_index !== undefined
                ? [trajectory.ts_frame_index]
                : [])
    );

    // Points on curve
    const departStartIdx = departCount > 0 ? (nFrames - departCount) : nFrames;
    frames.forEach((f, idx) => {
        const e = f.rel_energy_kcal !== undefined ? f.rel_energy_kcal : (f.energy_kcal !== undefined ? f.energy_kcal : 0.0);
        const x = toXIdx(idx);
        const y = toY(e);
        if (tsIndices.has(idx)) {
            ctx.fillStyle = '#e11d48';
        } else if (idx < asympCount || idx >= departStartIdx) {
            ctx.fillStyle = '#93c5fd';
        } else {
            ctx.fillStyle = '#3b82f6';
        }
        ctx.beginPath();
        ctx.arc(x, y, tsIndices.has(idx) ? 4.5 : 2.5, 0, Math.PI * 2);
        ctx.fill();
    });

    // Active Frame Highlight
    if (frames[currentIdx]) {
        const curF = frames[currentIdx];
        const curE = curF.rel_energy_kcal !== undefined ? curF.rel_energy_kcal : (curF.energy_kcal !== undefined ? curF.energy_kcal : 0.0);
        const curX = toXIdx(currentIdx);
        const curY = toY(curE);

        // Vertical highlight bar
        ctx.strokeStyle = 'rgba(239, 68, 68, 0.4)';
        ctx.lineWidth = 1.5;
        ctx.setLineDash([3, 3]);
        ctx.beginPath();
        ctx.moveTo(curX, padTop);
        ctx.lineTo(curX, padTop + plotH);
        ctx.stroke();
        ctx.setLineDash([]);

        // Active Ring
        ctx.fillStyle = '#ef4444';
        ctx.beginPath();
        ctx.arc(curX, curY, 6, 0, Math.PI * 2);
        ctx.fill();
        ctx.strokeStyle = '#fff';
        ctx.lineWidth = 2;
        ctx.stroke();

        // Active Energy Label (Dark text with subtle background for pristine contrast)
        const eStr = `${curE.toFixed(1)} kcal/mol`;
        ctx.font = 'bold 11px Inter, monospace, sans-serif';
        const txtW = ctx.measureText(eStr).width;
        const tagX = curX > w - txtW - 20 ? curX - txtW - 10 : curX + 10;
        const tagY = Math.max(padTop + 14, Math.min(curY - 4, padTop + plotH - 6));

        ctx.fillStyle = 'rgba(255, 255, 255, 0.9)';
        ctx.fillRect(tagX - 4, tagY - 11, txtW + 8, 15);
        ctx.strokeStyle = '#cbd5e1';
        ctx.lineWidth = 1;
        ctx.strokeRect(tagX - 4, tagY - 11, txtW + 8, 15);

        ctx.fillStyle = '#1e293b';
        ctx.textAlign = 'left';
        ctx.fillText(eStr, tagX, tagY);
    }

    // Text Labels
    ctx.fillStyle = '#64748b';
    ctx.font = '10.5px monospace';
    ctx.textAlign = 'left';
    ctx.fillText(`${maxE.toFixed(1)} kcal`, 4, padTop + 10);
    ctx.fillText(`${minE.toFixed(1)} kcal`, 4, padTop + plotH);
    ctx.fillText(`s: ${minS.toFixed(1)}`, padLeft, h - 8);

    const endX = padLeft + plotW;
    const endLabel = `s: +${maxS.toFixed(1)}`;
    const endW = ctx.measureText(endLabel).width;
    const endLabelX = endX - endW;
    ctx.fillText(endLabel, endLabelX, h - 8);

    if (trajectory.step_boundaries && trajectory.step_boundaries.length > 1) {
        let prevRight = padLeft + ctx.measureText(`s: ${minS.toFixed(1)}`).width + 8;
        trajectory.step_boundaries.forEach(sb => {
            if (!sb.is_barrierless && sb.ts_frame !== null && sb.ts_frame !== undefined && frames[sb.ts_frame]) {
                const tsX = toXIdx(sb.ts_frame);
                const lbl = `TS ${sb.step_index}`;
                const lblW = ctx.measureText(lbl).width;
                const drawX = Math.max(prevRight, Math.min(tsX - lblW / 2, endLabelX - lblW - 8));
                if (drawX + lblW + 6 <= endLabelX) {
                    ctx.fillText(lbl, drawX, h - 8);
                    prevRight = drawX + lblW + 8;
                }
            }
        });
    } else if (!trajectory.is_barrierless && trajectory.ts_frame_index !== null && trajectory.ts_frame_index !== undefined) {
        const startRight = padLeft + ctx.measureText(`s: ${minS.toFixed(1)}`).width + 8;
        const tsF = frames[trajectory.ts_frame_index];
        const tsS = tsF ? (tsF.s_arc !== undefined ? tsF.s_arc : 0) : 0;
        const tsX = toXIdx(trajectory.ts_frame_index);
        const tsLabel = `s: ${tsS.toFixed(1)} (TS)`;
        const tsW = ctx.measureText(tsLabel).width;
        const drawX = Math.max(startRight, Math.min(tsX - tsW / 2, endLabelX - tsW - 8));
        if (drawX >= startRight && drawX + tsW + 6 <= endLabelX) {
            ctx.fillText(tsLabel, drawX, h - 8);
        }
    } else if (trajectory.is_barrierless) {
        ctx.fillStyle = '#059669';
        ctx.fillText(`⚡ Barrierless`, padLeft + plotW / 2 - 30, h - 8);
    }

    // Interactive Click
    canvas.onclick = e => {
        const rect = canvas.getBoundingClientRect();
        const clickX = e.clientX - rect.left;
        let closestIdx = 0;
        let minDist = 9999;
        frames.forEach((f, idx) => {
            const x = toXIdx(idx);
            const dist = Math.abs(x - clickX);
            if (dist < minDist) {
                minDist = dist;
                closestIdx = idx;
            }
        });
        if (onPointClick) onPointClick(closestIdx);
    };
}
