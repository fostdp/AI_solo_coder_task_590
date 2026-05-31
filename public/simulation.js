const BOND_LENGTH = 0.142;
const Kb = 1.380649e-23;
const eV_to_J = 1.60218e-19;
const MELTING_TEMPERATURE = 4500;

class CarbonNanotube {
  constructor(type = 'armchair', n = 6, length = 8) {
    this.type = type;
    this.n = n;
    this.length = length;
    this.atoms = [];
    this.bonds = [];
    this.originalLength = 0;
    this.currentLength = 0;
    this.strain = 0;
    this.stress = 0;
    this.potentialEnergy = 0;
    this.hasStoneWalesDefect = false;
    this.defectLocation = null;
    this.isBroken = false;
    this.breakPoint = null;
    this.isMelting = false;
    this.meltProgress = 0;
    
    this.generateStructure();
  }

  generateStructure() {
    this.atoms = [];
    this.bonds = [];
    
    const a = Math.sqrt(3) * BOND_LENGTH;
    let radius, circumference;
    
    if (this.type === 'armchair') {
      radius = (a * this.n) / (2 * Math.PI);
      circumference = 2 * Math.PI * radius;
    } else {
      radius = (a * this.n * Math.sqrt(3)) / (2 * Math.PI);
      circumference = 2 * Math.PI * radius;
    }
    
    const atomsPerRing = this.type === 'armchair' ? 2 * this.n : 2 * this.n;
    const numRings = this.length;
    const ringSpacing = this.type === 'armchair' ? a / 2 : (a * Math.sqrt(3)) / 2;
    
    this.originalLength = (numRings - 1) * ringSpacing;
    
    for (let ring = 0; ring < numRings; ring++) {
      for (let i = 0; i < atomsPerRing; i++) {
        let angle = (2 * Math.PI * i) / atomsPerRing;
        
        if (this.type === 'armchair') {
          angle += (ring % 2) * (Math.PI / atomsPerRing);
        } else {
          if (ring % 2 === 1) {
            angle += Math.PI / atomsPerRing;
          }
        }
        
        const x = radius * Math.cos(angle);
        const y = radius * Math.sin(angle);
        const z = ring * ringSpacing;
        
        this.atoms.push({
          x, y, z,
          originalX: x,
          originalY: y,
          originalZ: z,
          vx: 0, vy: 0, vz: 0,
          ring,
          index: this.atoms.length,
          broken: false
        });
      }
    }
    
    this.generateBonds();
    this.currentLength = this.originalLength;
  }

  generateBonds() {
    this.bonds = [];
    
    const cutoff = BOND_LENGTH * 1.15;
    
    for (let i = 0; i < this.atoms.length; i++) {
      for (let j = i + 1; j < this.atoms.length; j++) {
        const dx = this.atoms[i].originalX - this.atoms[j].originalX;
        const dy = this.atoms[i].originalY - this.atoms[j].originalY;
        const dz = this.atoms[i].originalZ - this.atoms[j].originalZ;
        const dist = Math.sqrt(dx * dx + dy * dy + dz * dz);
        
        if (dist < cutoff) {
          this.bonds.push({
            atom1: i,
            atom2: j,
            originalLength: dist,
            broken: false
          });
        }
      }
    }
  }

  applyStrain(strainAmount) {
    if (this.isBroken) return;
    
    this.strain = strainAmount;
    const stretchFactor = 1 + strainAmount;
    
    for (const atom of this.atoms) {
      atom.z = atom.originalZ * stretchFactor;
    }
    
    this.currentLength = this.originalLength * stretchFactor;
    this.calculateStressAndEnergy();
  }

  calculateStressAndEnergy() {
    let totalEnergy = 0;
    let totalForce = 0;
    
    const k = 440;
    const D = 1.06;
    const r0 = BOND_LENGTH;
    const alpha = 2.625;
    
    for (const bond of this.bonds) {
      if (bond.broken) continue;
      
      const a1 = this.atoms[bond.atom1];
      const a2 = this.atoms[bond.atom2];
      
      const dx = a1.x - a2.x;
      const dy = a1.y - a2.y;
      const dz = a1.z - a2.z;
      const r = Math.sqrt(dx * dx + dy * dy + dz * dz);
      
      const deltaR = r - r0;
      totalEnergy += D * (Math.pow(1 - Math.exp(-alpha * deltaR), 2) - 1) + D;
      
      const force = 2 * D * alpha * Math.exp(-alpha * deltaR) * (1 - Math.exp(-alpha * deltaR));
      totalForce += Math.abs(force);
    }
    
    this.potentialEnergy = totalEnergy;
    
    const radius = this.type === 'armchair' 
      ? (Math.sqrt(3) * BOND_LENGTH * this.n) / (2 * Math.PI)
      : (Math.sqrt(3) * BOND_LENGTH * this.n * Math.sqrt(3)) / (2 * Math.PI);
    
    const area = Math.PI * Math.pow(radius, 2);
    const areaM2 = area * 1e-18;
    
    const avgForcePerBond = totalForce / this.bonds.filter(b => !b.broken).length;
    this.stress = Math.min(avgForcePerBond * 10, 150);
    
    if (this.strain > 0.05) {
      this.stress = Math.max(0, this.stress - (this.strain - 0.05) * 500);
    }
  }

  checkStoneWalesDefect(temperature) {
    if (this.hasStoneWalesDefect) return false;
    
    const baseProbability = 0.00001;
    const tempFactor = Math.exp(-temperature / 500);
    const strainFactor = Math.exp(this.strain * 20);
    
    const probability = baseProbability * (1 / tempFactor) * strainFactor;
    
    if (Math.random() < probability && this.strain > 0.08) {
      this.formStoneWalesDefect();
      return true;
    }
    
    return false;
  }

  formStoneWalesDefect() {
    this.hasStoneWalesDefect = true;
    
    const eligibleAtoms = this.atoms.filter(a => 
      a.ring > 2 && a.ring < this.length - 2 && !a.broken
    );
    
    if (eligibleAtoms.length === 0) return;
    
    const centerAtom = eligibleAtoms[Math.floor(Math.random() * eligibleAtoms.length)];
    this.defectLocation = { x: centerAtom.x, y: centerAtom.y, z: centerAtom.z };
    
    const nearbyBonds = this.bonds.filter(bond => {
      const a1 = this.atoms[bond.atom1];
      const a2 = this.atoms[bond.atom2];
      const d1 = Math.sqrt(
        Math.pow(a1.x - centerAtom.x, 2) + 
        Math.pow(a1.y - centerAtom.y, 2) + 
        Math.pow(a1.z - centerAtom.z, 2)
      );
      const d2 = Math.sqrt(
        Math.pow(a2.x - centerAtom.x, 2) + 
        Math.pow(a2.y - centerAtom.y, 2) + 
        Math.pow(a2.z - centerAtom.z, 2)
      );
      return d1 < 0.5 || d2 < 0.5;
    });
    
    if (nearbyBonds.length >= 2) {
      nearbyBonds[0].stoneWales = true;
      nearbyBonds[1].stoneWales = true;
    }
  }

  checkFracture() {
    if (this.isBroken) return false;
    
    const fractureStrain = this.hasStoneWalesDefect ? 
      0.12 + Math.random() * 0.05 : 
      0.18 + Math.random() * 0.08;
    
    if (this.strain > fractureStrain) {
      this.breakNanotube();
      return true;
    }
    
    return false;
  }

  breakNanotube() {
    this.isBroken = true;
    this.breakPoint = this.hasStoneWalesDefect ? 
      this.defectLocation.z : 
      this.currentLength * (0.4 + Math.random() * 0.2);
    
    for (const atom of this.atoms) {
      if (Math.abs(atom.z - this.breakPoint) < 0.2) {
        atom.broken = true;
      }
    }
    
    for (const bond of this.bonds) {
      const a1 = this.atoms[bond.atom1];
      const a2 = this.atoms[bond.atom2];
      
      if ((a1.z < this.breakPoint && a2.z > this.breakPoint) ||
          (a1.z > this.breakPoint && a2.z < this.breakPoint)) {
        bond.broken = true;
      }
    }
    
    this.stress = 0;
  }

  checkMelting(temperature, dt) {
    if (this.isBroken) return false;
    
    if (temperature > MELTING_TEMPERATURE) {
      if (!this.isMelting) {
        this.isMelting = true;
      }
      
      this.meltProgress += dt * 0.5;
      
      const meltProbability = Math.min(0.02 * (temperature - MELTING_TEMPERATURE) / 1000, 0.1);
      
      for (const bond of this.bonds) {
        if (!bond.broken && Math.random() < meltProbability * dt * 60) {
          bond.broken = true;
        }
      }
      
      const unbrokenBonds = this.bonds.filter(b => !b.broken).length;
      if (unbrokenBonds < this.bonds.length * 0.3) {
        this.isBroken = true;
        this.stress = 0;
        return true;
      }
    }
    
    return false;
  }

  applyThermalNoise(temperature) {
    const noise = Math.sqrt(temperature) * 0.002;
    
    for (const atom of this.atoms) {
      if (!atom.broken) {
        atom.thermalX = (Math.random() - 0.5) * noise;
        atom.thermalY = (Math.random() - 0.5) * noise;
        atom.thermalZ = (Math.random() - 0.5) * noise * 0.5;
      }
    }
    
    if (this.isMelting) {
      for (const atom of this.atoms) {
        if (!atom.broken) {
          atom.vx = (atom.vx || 0) + (Math.random() - 0.5) * 0.01;
          atom.vy = (atom.vy || 0) + (Math.random() - 0.5) * 0.01;
          atom.vz = (atom.vz || 0) + (Math.random() - 0.5) * 0.005;
          
          atom.thermalX = (atom.thermalX || 0) + atom.vx;
          atom.thermalY = (atom.thermalY || 0) + atom.vy;
          atom.thermalZ = (atom.thermalZ || 0) + atom.vz;
        }
      }
    }
  }

  getAtomPositions() {
    return this.atoms.map(atom => ({
      x: atom.x + (atom.thermalX || 0),
      y: atom.y + (atom.thermalY || 0),
      z: atom.z + (atom.thermalZ || 0),
      broken: atom.broken,
      ring: atom.ring
    }));
  }
}

class CNTStressStrainSimulator {
  constructor() {
    this.cnt = null;
    this.strainRate = 0.01;
    this.temperature = 300;
    this.time = 0;
    this.running = false;
    this.paused = false;
    this.simulationId = null;
    this.stressStrainData = [];
    this.defectSnapshots = [];
    this.onUpdate = null;
    this.onDefect = null;
    this.onFracture = null;
    this.onSnapshot = null;
    this.lastSnapshotStrain = 0;
  }

  initialize(type = 'armchair') {
    this.cnt = new CarbonNanotube(type, 6, 12);
    this.time = 0;
    this.stressStrainData = [{ strain: 0, stress: 0 }];
    return this.cnt;
  }

  setStrainRate(rate) {
    this.strainRate = rate;
  }

  setTemperature(temp) {
    this.temperature = temp;
  }

  start() {
    this.running = true;
    this.paused = false;
  }

  pause() {
    this.paused = !this.paused;
    return this.paused;
  }

  stop() {
    this.running = false;
  }

  step(dt = 0.016) {
    if (!this.running || this.paused || !this.cnt) return null;
    
    this.time += dt;
    
    if (!this.cnt.isBroken) {
      if (this.strainRate > 0) {
        const strainIncrement = this.strainRate * dt * 0.1;
        const newStrain = this.cnt.strain + strainIncrement;
        this.cnt.applyStrain(newStrain);
      } else {
        this.cnt.applyStrain(this.cnt.strain);
      }
      
      this.cnt.applyThermalNoise(this.temperature);
      
      if (this.cnt.checkMelting(this.temperature, dt)) {
        if (this.onFracture) this.onFracture(this.cnt);
        this.running = false;
      }
      
      if (this.cnt.checkStoneWalesDefect(this.temperature)) {
        if (this.onDefect) this.onDefect(this.cnt);
        this.recordSnapshot('Stone-Wales-Formation');
      }
      
      if (this.cnt.hasStoneWalesDefect && 
          this.cnt.strain - this.lastSnapshotStrain > 0.01) {
        this.recordSnapshot('Defect-Evolution');
        this.lastSnapshotStrain = this.cnt.strain;
      }
      
      if (this.cnt.checkFracture()) {
        this.recordSnapshot('Fracture-Initiation');
        if (this.onFracture) this.onFracture(this.cnt);
        this.running = false;
        setTimeout(() => this.recordSnapshot('Post-Fracture'), 100);
      }
      
      if (this.stressStrainData.length === 0 || 
          this.cnt.strain - this.stressStrainData[this.stressStrainData.length - 1].strain > 0.002) {
        this.stressStrainData.push({
          strain: this.cnt.strain,
          stress: this.cnt.stress
        });
      }
    }
    
    if (this.onUpdate) {
      this.onUpdate(this.cnt, this.time);
    }
    
    return this.cnt;
  }

  recordSnapshot(type) {
    const snapshot = {
      type: type,
      strain: this.cnt.strain,
      stress: this.cnt.stress,
      time: this.time,
      atomPositions: this.cnt.getAtomPositions(),
      hasStoneWalesDefect: this.cnt.hasStoneWalesDefect,
      isBroken: this.cnt.isBroken
    };
    this.defectSnapshots.push(snapshot);
    
    if (this.onSnapshot) {
      this.onSnapshot(snapshot);
    }
  }

  getResults() {
    return {
      maxStress: Math.max(...this.stressStrainData.map(d => d.stress)),
      fractureStrain: this.cnt?.strain || 0,
      hasStoneWalesDefect: this.cnt?.hasStoneWalesDefect || false,
      stressStrainData: this.stressStrainData,
      defectSnapshots: this.defectSnapshots,
      isMelting: this.cnt?.isMelting || false
    };
  }
}

class CNT3DVisualizer {
  constructor(canvas) {
    this.canvas = canvas;
    this.ctx = canvas.getContext('2d');
    this.width = canvas.width;
    this.height = canvas.height;
    this.camera = {
      rotationX: 0.4,
      rotationY: 0.5,
      zoom: 120,
      centerX: 0,
      centerY: 0
    };
    this.isDragging = false;
    this.lastMouseX = 0;
    this.lastMouseY = 0;
    this.autoRotate = true;
    
    this.setupControls();
  }

  setupControls() {
    this.canvas.addEventListener('mousedown', (e) => {
      this.isDragging = true;
      this.autoRotate = false;
      this.lastMouseX = e.clientX;
      this.lastMouseY = e.clientY;
    });
    
    this.canvas.addEventListener('mousemove', (e) => {
      if (this.isDragging) {
        const deltaX = e.clientX - this.lastMouseX;
        const deltaY = e.clientY - this.lastMouseY;
        this.camera.rotationY += deltaX * 0.01;
        this.camera.rotationX += deltaY * 0.01;
        this.lastMouseX = e.clientX;
        this.lastMouseY = e.clientY;
      }
    });
    
    this.canvas.addEventListener('mouseup', () => {
      this.isDragging = false;
    });
    
    this.canvas.addEventListener('mouseleave', () => {
      this.isDragging = false;
    });
    
    this.canvas.addEventListener('wheel', (e) => {
      e.preventDefault();
      this.camera.zoom *= e.deltaY > 0 ? 0.95 : 1.05;
      this.camera.zoom = Math.max(30, Math.min(300, this.camera.zoom));
    });
  }

  project(x, y, z) {
    const cosX = Math.cos(this.camera.rotationX);
    const sinX = Math.sin(this.camera.rotationX);
    const cosY = Math.cos(this.camera.rotationY);
    const sinY = Math.sin(this.camera.rotationY);
    
    let x1 = x * cosY - z * sinY;
    let z1 = x * sinY + z * cosY;
    
    let y1 = y * cosX - z1 * sinX;
    let z2 = y * sinX + z1 * cosX;
    
    const scale = this.camera.zoom / (z2 + 10);
    
    return {
      x: this.width / 2 + x1 * scale,
      y: this.height / 2 + y1 * scale,
      z: z2,
      scale
    };
  }

  render(cnt) {
    const ctx = this.ctx;
    
    ctx.fillStyle = '#0d0d1a';
    ctx.fillRect(0, 0, this.width, this.height);
    
    this.drawGrid();
    
    if (!cnt) return;
    
    if (this.autoRotate) {
      this.camera.rotationY += 0.003;
    }
    
    const atoms = cnt.getAtomPositions();
    const bonds = cnt.bonds;
    
    const renderData = [];
    
    for (const bond of bonds) {
      const a1 = atoms[bond.atom1];
      const a2 = atoms[bond.atom2];
      
      const p1 = this.project(a1.x, a1.y, a1.z);
      const p2 = this.project(a2.x, a2.y, a2.z);
      
      renderData.push({
        type: 'bond',
        z: (p1.z + p2.z) / 2,
        data: { p1, p2, broken: bond.broken, stoneWales: bond.stoneWales }
      });
    }
    
    for (let i = 0; i < atoms.length; i++) {
      const atom = atoms[i];
      const p = this.project(atom.x, atom.y, atom.z);
      
      renderData.push({
        type: 'atom',
        z: p.z,
        data: { p, broken: atom.broken }
      });
    }
    
    renderData.sort((a, b) => b.z - a.z);
    
    for (const item of renderData) {
      if (item.type === 'bond') {
        this.drawBond(item.data);
      } else {
        this.drawAtom(item.data);
      }
    }
    
    if (cnt.hasStoneWalesDefect && cnt.defectLocation) {
      const defectPos = this.project(
        cnt.defectLocation.x,
        cnt.defectLocation.y,
        cnt.defectLocation.z
      );
      ctx.strokeStyle = '#ff5722';
      ctx.lineWidth = 2;
      ctx.beginPath();
      ctx.arc(defectPos.x, defectPos.y, 20 * defectPos.scale / 2, 0, Math.PI * 2);
      ctx.stroke();
    }
  }

  drawGrid() {
    const ctx = this.ctx;
    ctx.strokeStyle = 'rgba(0, 100, 150, 0.1)';
    ctx.lineWidth = 1;
    
    for (let i = -5; i <= 5; i++) {
      const p1 = this.project(-3, 0, i * 0.5);
      const p2 = this.project(3, 0, i * 0.5);
      ctx.beginPath();
      ctx.moveTo(p1.x, p1.y);
      ctx.lineTo(p2.x, p2.y);
      ctx.stroke();
    }
  }

  drawBond({ p1, p2, broken, stoneWales }) {
    const ctx = this.ctx;
    
    if (broken) {
      ctx.strokeStyle = 'rgba(255, 100, 100, 0.3)';
      ctx.setLineDash([5, 5]);
    } else if (stoneWales) {
      ctx.strokeStyle = '#ff5722';
      ctx.lineWidth = 3;
    } else {
      ctx.strokeStyle = '#4a90a4';
      ctx.lineWidth = 2;
    }
    
    ctx.beginPath();
    ctx.moveTo(p1.x, p1.y);
    ctx.lineTo(p2.x, p2.y);
    ctx.stroke();
    
    ctx.setLineDash([]);
    ctx.lineWidth = 2;
  }

  drawAtom({ p, broken }) {
    const ctx = this.ctx;
    const radius = Math.max(3, 6 * p.scale / 2);
    
    const gradient = ctx.createRadialGradient(p.x, p.y, 0, p.x, p.y, radius);
    
    if (broken) {
      gradient.addColorStop(0, '#ff6666');
      gradient.addColorStop(1, '#aa3333');
    } else {
      gradient.addColorStop(0, '#66ccff');
      gradient.addColorStop(0.5, '#3399cc');
      gradient.addColorStop(1, '#1a6699');
    }
    
    ctx.fillStyle = gradient;
    ctx.beginPath();
    ctx.arc(p.x, p.y, radius, 0, Math.PI * 2);
    ctx.fill();
    
    ctx.fillStyle = 'rgba(255, 255, 255, 0.4)';
    ctx.beginPath();
    ctx.arc(p.x - radius * 0.3, p.y - radius * 0.3, radius * 0.3, 0, Math.PI * 2);
    ctx.fill();
  }
}

class StressStrainChart {
  constructor(canvas) {
    this.canvas = canvas;
    this.ctx = canvas.getContext('2d');
    this.data = [];
  }

  update(data) {
    this.data = data;
    this.render();
  }

  render() {
    const ctx = this.ctx;
    const width = this.canvas.width;
    const height = this.canvas.height;
    const padding = { top: 20, right: 20, bottom: 30, left: 50 };
    
    ctx.fillStyle = '#0a0a15';
    ctx.fillRect(0, 0, width, height);
    
    if (this.data.length < 2) return;
    
    const maxStrain = Math.max(0.2, ...this.data.map(d => d.strain));
    const maxStress = Math.max(50, ...this.data.map(d => d.stress));
    
    const chartWidth = width - padding.left - padding.right;
    const chartHeight = height - padding.top - padding.bottom;
    
    ctx.strokeStyle = '#1a2a3a';
    ctx.lineWidth = 1;
    
    for (let i = 0; i <= 5; i++) {
      const x = padding.left + (i / 5) * chartWidth;
      ctx.beginPath();
      ctx.moveTo(x, padding.top);
      ctx.lineTo(x, height - padding.bottom);
      ctx.stroke();
    }
    
    for (let i = 0; i <= 5; i++) {
      const y = padding.top + (i / 5) * chartHeight;
      ctx.beginPath();
      ctx.moveTo(padding.left, y);
      ctx.lineTo(width - padding.right, y);
      ctx.stroke();
    }
    
    ctx.strokeStyle = '#00d4ff';
    ctx.lineWidth = 2;
    ctx.beginPath();
    
    for (let i = 0; i < this.data.length; i++) {
      const point = this.data[i];
      const x = padding.left + (point.strain / maxStrain) * chartWidth;
      const y = height - padding.bottom - (point.stress / maxStress) * chartHeight;
      
      if (i === 0) {
        ctx.moveTo(x, y);
      } else {
        ctx.lineTo(x, y);
      }
    }
    ctx.stroke();
    
    ctx.fillStyle = '#888';
    ctx.font = '10px Arial';
    ctx.textAlign = 'center';
    
    for (let i = 0; i <= 5; i++) {
      const x = padding.left + (i / 5) * chartWidth;
      const value = (maxStrain * i / 5).toFixed(2);
      ctx.fillText(value, x, height - 8);
    }
    
    ctx.textAlign = 'right';
    for (let i = 0; i <= 5; i++) {
      const y = height - padding.bottom - (i / 5) * chartHeight;
      const value = (maxStress * i / 5).toFixed(0);
      ctx.fillText(value, padding.left - 5, y + 3);
    }
    
    ctx.fillStyle = '#00d4ff';
    ctx.font = '11px Arial';
    ctx.textAlign = 'center';
    ctx.fillText('应变 ε', width / 2, height - 5);
    
    ctx.save();
    ctx.translate(12, height / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.fillText('应力 σ (GPa)', 0, 0);
    ctx.restore();
  }
}
