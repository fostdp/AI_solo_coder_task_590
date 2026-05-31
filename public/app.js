document.addEventListener('DOMContentLoaded', () => {
  const canvas = document.getElementById('cntCanvas');
  const stressStrainCanvas = document.getElementById('stressStrainCanvas');
  
  const visualizer = new CNT3DVisualizer(canvas);
  const stressChart = new StressStrainChart(stressStrainCanvas);
  
  const strainRateSlider = document.getElementById('strainRate');
  const strainRateValue = document.getElementById('strainRateValue');
  const temperatureSlider = document.getElementById('temperature');
  const temperatureValue = document.getElementById('temperatureValue');
  const cntTypeSelect = document.getElementById('cntType');
  const modeSelect = document.createElement('select');
  
  const strainValue = document.getElementById('strainValue');
  const stressValue = document.getElementById('stressValue');
  const atomCount = document.getElementById('atomCount');
  const energyValue = document.getElementById('energyValue');
  const kineticValue = document.createElement('span');
  const modeIndicator = document.createElement('div');
  
  const startBtn = document.getElementById('startBtn');
  const pauseBtn = document.getElementById('pauseBtn');
  const resetBtn = document.getElementById('resetBtn');
  
  const statusEl = document.getElementById('status');
  const defectIndicator = document.getElementById('defectIndicator');
  const defectDot = defectIndicator.querySelector('.indicator-dot');
  const defectText = document.getElementById('defectText');
  
  const historyList = document.getElementById('historyList');
  
  let cnt = null;
  let animationId = null;
  let lastTime = 0;
  let simulationSaved = false;
  let running = false;
  let paused = false;
  let strainRate = 0.01;
  let temperature = 300;
  let simulationMode = 'hybrid';
  let stressStrainData = [];
  let defectSnapshots = [];
  let lastSnapshotStrain = 0;
  let time = 0;
  
  function initializeSimulation() {
    const type = cntTypeSelect.value;
    cnt = new AdvancedCNTSimulation(type, 6, 12);
    cnt.setTemperature(temperature);
    cnt.staticRelax();
    
    stressStrainData = [{ strain: 0, stress: 0 }];
    defectSnapshots = [];
    lastSnapshotStrain = 0;
    time = 0;
    
    visualizer.render(cnt);
    updateUI();
    stressChart.update(stressStrainData);
    
    setStatus('准备就绪');
    setDefect(false, false);
    setModeIndicator('static');
    startBtn.disabled = false;
    pauseBtn.disabled = true;
    pauseBtn.textContent = '暂停';
    simulationSaved = false;
  }
  
  function updateUI() {
    if (!cnt) return;
    
    strainValue.textContent = cnt.strain.toFixed(3);
    stressValue.textContent = cnt.stress.toFixed(2);
    atomCount.textContent = cnt.atoms.length;
    energyValue.textContent = cnt.potentialEnergy.toFixed(1);
  }
  
  function setStatus(text) {
    statusEl.textContent = text;
  }
  
  function setDefect(hasDefect, isMelting = false) {
    if (isMelting) {
      defectDot.classList.add('active');
      defectDot.style.background = '#ff9800';
      defectText.textContent = '结构熔化';
    } else if (hasDefect) {
      defectDot.classList.add('active');
      defectDot.style.background = '#ff5722';
      defectText.textContent = 'Stone-Wales缺陷';
    } else {
      defectDot.classList.remove('active');
      defectDot.style.background = '';
      defectText.textContent = '无缺陷';
    }
  }
  
  function setModeIndicator(mode) {
    modeIndicator.textContent = mode === 'static' ? '模式: 静力学' : 
                               mode === 'dynamic' ? '模式: 动力学' : '模式: 混合';
    modeIndicator.style.color = mode === 'static' ? '#4caf50' : 
                                mode === 'dynamic' ? '#ff9800' : '#00d4ff';
  }
  
  function recordSnapshot(type) {
    const snapshot = {
      type: type,
      strain: cnt.strain,
      stress: cnt.stress,
      time: time,
      atomPositions: cnt.getAtomPositions(),
      hasStoneWalesDefect: cnt.hasStoneWalesDefect,
      isBroken: cnt.isBroken
    };
    defectSnapshots.push(snapshot);
  }
  
  async function saveAllSnapshots(simulationId, snapshots) {
    if (snapshots.length === 0) return;
    
    try {
      const response = await fetch('/api/snapshots/batch', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({
          simulation_id: simulationId,
          snapshots: snapshots.map((s, idx) => ({
            ...s,
            snapshot_order: idx,
            defect_severity: calculateDefectSeverity(s),
            phase: determinePhase(s, idx, snapshots.length)
          }))
        })
      });
      const result = await response.json();
      console.log(`Saved ${result.count} snapshots`);
    } catch (e) {
      console.log('Could not save batch snapshots, falling back to individual:', e);
      for (let i = 0; i < snapshots.length; i++) {
        try {
          await fetch('/api/snapshots', {
            method: 'POST',
            headers: { 'Content-Type': 'application/json' },
            body: JSON.stringify({
              simulation_id: simulationId,
              snapshot_order: i,
              strain: snapshots[i].strain,
              stress: snapshots[i].stress,
              atom_positions: snapshots[i].atomPositions,
              defect_type: snapshots[i].type,
              defect_severity: calculateDefectSeverity(snapshots[i]),
              snapshot_time: snapshots[i].time,
              phase: determinePhase(snapshots[i], i, snapshots.length)
            })
          });
        } catch (e2) {
          console.log('Could not save snapshot:', e2);
        }
      }
    }
  }

  function calculateDefectSeverity(snapshot) {
    if (snapshot.type === 'Initial' || snapshot.type === 'elastic') return 0;
    if (snapshot.type === 'Stone-Wales-Formation') return 0.3;
    if (snapshot.type === 'Defect-Evolution') return 0.5 + Math.random() * 0.2;
    if (snapshot.type === 'Fracture-Initiation') return 0.9;
    if (snapshot.type === 'Post-Fracture') return 1.0;
    return 0.1;
  }

  function determinePhase(snapshot, index, total) {
    if (snapshot.type === 'Initial' || snapshot.strain < 0.03) return 'elastic';
    if (snapshot.type === 'Stone-Wales-Formation') return 'defect-nucleation';
    if (snapshot.type === 'Defect-Evolution') return 'defect-growth';
    if (snapshot.type === 'Fracture-Initiation') return 'fracture';
    if (snapshot.type === 'Post-Fracture' || snapshot.isBroken) return 'post-fracture';
    if (index / total > 0.7) return 'plastic';
    return 'elastic';
  }

  function determineFailureMode() {
    if (cnt.isMelting) return 'melting';
    if (cnt.hasStoneWalesDefect) return 'defect-induced';
    return 'brittle-tensile';
  }

  async function saveSimulation() {
    const maxStress = Math.max(...stressStrainData.map(d => d.stress));
    
    try {
      const response = await fetch('/api/simulations', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({
          temperature: temperature,
          strain_rate: strainRate,
          cnt_type: cntTypeSelect.value,
          max_stress: maxStress,
          fracture_strain: cnt.strain,
          has_stone_wales_defect: cnt.hasStoneWalesDefect,
          failure_mode: determineFailureMode()
        })
      });
      
      const data = await response.json();
      
      if (defectSnapshots.length > 0) {
        await saveAllSnapshots(data.id, defectSnapshots);
      }
      
      loadHistory();
    } catch (e) {
      console.log('Could not save simulation:', e);
    }
  }
  
  async function loadHistory() {
    try {
      const response = await fetch('/api/simulations');
      const simulations = await response.json();
      
      if (simulations.length === 0) {
        historyList.innerHTML = '<p class="empty-history">暂无模拟记录</p>';
        return;
      }
      
      historyList.innerHTML = simulations.map(sim => `
        <div class="history-item">
          <div>#${sim.id} - ${new Date(sim.created_at).toLocaleString()}</div>
          <div class="history-stats">
            <span>σ_max: ${sim.max_stress.toFixed(1)} GPa</span>
            <span>ε_f: ${sim.fracture_strain.toFixed(3)}</span>
          </div>
          <div class="history-stats">
            <span>T: ${sim.temperature}K</span>
            <span>类型: ${sim.cnt_type || 'armchair'}</span>
          </div>
          <div class="history-stats">
            <span>${sim.has_stone_wales_defect ? '⚠️ 含缺陷' : '无缺陷'}</span>
            <span>失效: ${sim.failure_mode || 'tensile'}</span>
          </div>
        </div>
      `).join('');
    } catch (e) {
      console.log('Could not load history:', e);
    }
  }
  
  function shouldSwitchToDynamic() {
    if (simulationMode !== 'hybrid') return simulationMode === 'dynamic';
    
    const hasHighStrain = cnt.strain > 0.06;
    const hasDefect = cnt.hasStoneWalesDefect;
    const highTemp = temperature > 2000;
    const rapidLoading = strainRate > 0.03;
    
    return hasHighStrain || hasDefect || highTemp || rapidLoading;
  }
  
  function animate(currentTime) {
    const dt = Math.min((currentTime - lastTime) / 1000, 0.05);
    lastTime = currentTime;
    
    if (running && !paused && cnt && !cnt.isBroken) {
      time += dt;
      
      const useDynamic = shouldSwitchToDynamic();
      setModeIndicator(useDynamic ? 'dynamic' : 'static');
      
      if (strainRate > 0) {
        const strainIncrement = strainRate * dt * 0.05;
        const newStrain = Math.min(cnt.strain + strainIncrement, 0.3);
        cnt.applyStrain(newStrain);
      }
      
      if (useDynamic) {
        for (let i = 0; i < 5; i++) {
          cnt.dynamicStep();
        }
      } else {
        cnt.staticRelax();
      }
      
      if (stressStrainData.length === 0 || 
          cnt.strain - stressStrainData[stressStrainData.length - 1].strain > 0.002) {
        stressStrainData.push({
          strain: cnt.strain,
          stress: cnt.stress
        });
      }
      
      if (cnt.hasStoneWalesDefect && defectSnapshots.length === 0) {
        recordSnapshot('Stone-Wales-Formation');
        setStatus('形成Stone-Wales缺陷');
        lastSnapshotStrain = cnt.strain;
      }
      
      if (cnt.hasStoneWalesDefect && cnt.strain - lastSnapshotStrain > 0.01 && !cnt.isBroken) {
        recordSnapshot('Defect-Evolution');
        lastSnapshotStrain = cnt.strain;
      }
      
      if (cnt.isMelting) {
        setDefect(cnt.hasStoneWalesDefect, true);
        if (!cnt.isBroken) {
          setStatus('熔化中...');
        }
      } else if (cnt.hasStoneWalesDefect) {
        setDefect(true, false);
      }
      
      if (cnt.isBroken) {
        recordSnapshot('Fracture-Initiation');
        
        if (cnt.isMelting) {
          setStatus('已熔化');
        } else {
          setStatus('已断裂');
        }
        running = false;
        startBtn.disabled = false;
        pauseBtn.disabled = true;
        
        if (!simulationSaved) {
          simulationSaved = true;
          saveSimulation();
        }
      }
    }
    
    if (cnt) {
      visualizer.render(cnt);
      updateUI();
      stressChart.update(stressStrainData);
    }
    
    animationId = requestAnimationFrame(animate);
  }
  
  strainRateSlider.addEventListener('input', (e) => {
    strainRate = parseFloat(e.target.value);
    strainRateValue.textContent = strainRate.toFixed(3);
  });
  
  temperatureSlider.addEventListener('input', (e) => {
    temperature = parseInt(e.target.value);
    temperatureValue.textContent = temperature;
    if (cnt) cnt.setTemperature(temperature);
  });
  
  cntTypeSelect.addEventListener('change', () => {
    if (!running) {
      initializeSimulation();
    }
  });
  
  startBtn.addEventListener('click', () => {
    if (!cnt) {
      initializeSimulation();
    }
    
    running = true;
    paused = false;
    setStatus('拉伸中...');
    startBtn.disabled = true;
    pauseBtn.disabled = false;
    simulationSaved = false;
  });
  
  pauseBtn.addEventListener('click', () => {
    paused = !paused;
    pauseBtn.textContent = paused ? '继续' : '暂停';
    setStatus(paused ? '已暂停' : '拉伸中...');
  });
  
  resetBtn.addEventListener('click', () => {
    running = false;
    paused = false;
    initializeSimulation();
    startBtn.disabled = false;
    pauseBtn.disabled = true;
    pauseBtn.textContent = '暂停';
  });
  
  initializeSimulation();
  loadHistory();
  
  if (!animationId) {
    lastTime = performance.now();
    animationId = requestAnimationFrame(animate);
  }
});
