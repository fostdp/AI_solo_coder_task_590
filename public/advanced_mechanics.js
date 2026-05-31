const BOND_LENGTH = 0.142;
const MASS_C = 12.011;
const KB = 8.617333262e-5;
const FS_TO_PS = 0.001;

class AIREBOPotential {
  constructor() {
    this.rMin = 0.1;
    this.rMax = 0.2;
    this.rCut = 0.35;
    
    this.epsilon = 0.003207;
    this.sigma = 0.3407;
    
    this.CC = [
      { b: 1.0, r0: 0.1244, D: 6.0, beta: 51.0523 },
      { b: 2.0, r0: 0.1418, D: 5.0, beta: 34.1393 },
      { b: 3.0, r0: 0.1503, D: 4.6, beta: 27.8578 }
    ];
    
    this.SIJ = 1.39;
    this.QIJ = 0.309;
    this.alpha = 4.5665;
    this.AIJ = 1544.0;
    this.BIJ = 70.064;
    
    this.torsionWeight = 0.00018;
  }

  fCut(r) {
    if (r < this.rMin) return 1.0;
    if (r > this.rCut) return 0.0;
    const t = (r - this.rMin) / (this.rCut - this.rMin);
    return 0.5 * (1 + Math.cos(Math.PI * t));
  }

  bondOrder(i, j, atoms, neighbors) {
    let bij = 0;
    const atomI = atoms[i];
    const atomJ = atoms[j];
    
    const neighborsI = neighbors[i] || [];
    const neighborsJ = neighbors[j] || [];
    
    for (const bond of this.CC) {
      const rij = this.distance(atomI, atomJ);
      const Nconj = neighborsI.filter(k => k !== j).length;
      const delta = bond.b + (Nconj > 2 ? (Nconj - 2) * 0.1 : 0);
      
      bij += Math.exp(-Math.pow(rij - bond.r0, 2) * bond.beta) * delta;
    }
    
    return Math.sqrt(bij);
  }

  distance(a, b) {
    const dx = a.x - b.x;
    const dy = a.y - b.y;
    const dz = a.z - b.z;
    return Math.sqrt(dx * dx + dy * dy + dz * dz);
  }

  calculateBondEnergy(i, j, atoms, neighbors) {
    const a = atoms[i];
    const b = atoms[j];
    const r = this.distance(a, b);
    
    if (r > this.rCut) return 0;
    
    const fC = this.fCut(r);
    const bij = this.bondOrder(i, j, atoms, neighbors);
    
    const repulsion = this.AIJ * Math.exp(-this.alpha * r / this.sigma);
    const attraction = this.BIJ * bij * Math.exp(-this.QIJ * r / this.sigma);
    
    return fC * (repulsion - attraction);
  }

  calculateVdWEnergy(i, j, atoms) {
    const a = atoms[i];
    const b = atoms[j];
    const r = this.distance(a, b);
    
    if (r < this.rCut * 0.8) return 0;
    if (r > this.rCut * 2) return 0;
    
    const fC = this.fCut(r);
    const sigmaR6 = Math.pow(this.sigma / r, 6);
    const sigmaR12 = sigmaR6 * sigmaR6;
    
    return this.epsilon * fC * (sigmaR12 - 2 * sigmaR6);
  }

  calculateTorsionEnergy(i, j, k, l, atoms) {
    if (!atoms[i] || !atoms[j] || !atoms[k] || !atoms[l]) return 0;
    
    const a = atoms[i];
    const b = atoms[j];
    const c = atoms[k];
    const d = atoms[l];
    
    const r1 = { x: b.x - a.x, y: b.y - a.y, z: b.z - a.z };
    const r2 = { x: c.x - b.x, y: c.y - b.y, z: c.z - b.z };
    const r3 = { x: d.x - c.x, y: d.y - c.y, z: d.z - c.z };
    
    const cross1 = this.cross(r1, r2);
    const cross2 = this.cross(r2, r3);
    const cosPhi = this.dot(cross1, cross2) / 
                   (this.norm(cross1) * this.norm(cross2) + 1e-10);
    const phi = Math.acos(Math.max(-1, Math.min(1, cosPhi)));
    
    return this.torsionWeight * (1 + Math.cos(4 * phi));
  }

  cross(a, b) {
    return {
      x: a.y * b.z - a.z * b.y,
      y: a.z * b.x - a.x * b.z,
      z: a.x * b.y - a.y * b.x
    };
  }

  dot(a, b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
  }

  norm(v) {
    return Math.sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
  }

  calculateForce(i, atoms, neighbors, bonds) {
    const force = { x: 0, y: 0, z: 0 };
    const atom = atoms[i];
    const dr = 0.0001;
    
    for (const axis of ['x', 'y', 'z']) {
      atom[axis] += dr;
      const ePlus = this.calculateAtomEnergy(i, atoms, neighbors, bonds);
      
      atom[axis] -= 2 * dr;
      const eMinus = this.calculateAtomEnergy(i, atoms, neighbors, bonds);
      
      atom[axis] += dr;
      force[axis] = -(ePlus - eMinus) / (2 * dr);
    }
    
    return force;
  }

  calculateAtomEnergy(i, atoms, neighbors, bonds) {
    let energy = 0;
    const atomNeighbors = neighbors[i] || [];
    
    for (const j of atomNeighbors) {
      if (j > i) {
        energy += this.calculateBondEnergy(i, j, atoms, neighbors);
      }
    }
    
    for (let j = 0; j < atoms.length; j++) {
      if (j !== i && !atomNeighbors.includes(j)) {
        energy += this.calculateVdWEnergy(i, j, atoms) * 0.5;
      }
    }
    
    return energy;
  }
}

class ConjugateGradientMinimizer {
  constructor(potential) {
    this.potential = potential;
    this.maxIterations = 500;
    this.tolerance = 1e-6;
    this.energyTolerance = 1e-8;
  }

  minimize(atoms, neighbors, bonds) {
    const n = atoms.length;
    let forces = atoms.map((_, i) => 
      this.potential.calculateForce(i, atoms, neighbors, bonds)
    );
    
    let searchDir = forces.map(f => ({ ...f }));
    let prevForceMagSq = forces.reduce((sum, f) => 
      sum + f.x * f.x + f.y * f.y + f.z * f.z, 0
    );
    
    let prevEnergy = this.calculateTotalEnergy(atoms, neighbors, bonds);
    let converged = false;
    
    for (let iter = 0; iter < this.maxIterations; iter++) {
      const maxForce = Math.max(...forces.map(f => 
        Math.sqrt(f.x * f.x + f.y * f.y + f.z * f.z)
      ));
      
      if (maxForce < this.tolerance) {
        converged = true;
        break;
      }
      
      const stepSize = this.lineSearch(atoms, forces, searchDir, neighbors, bonds);
      
      for (let i = 0; i < n; i++) {
        atoms[i].x += stepSize * searchDir[i].x;
        atoms[i].y += stepSize * searchDir[i].y;
        atoms[i].z += stepSize * searchDir[i].z;
      }
      
      forces = atoms.map((_, i) => 
        this.potential.calculateForce(i, atoms, neighbors, bonds)
      );
      
      const currForceMagSq = forces.reduce((sum, f) => 
        sum + f.x * f.x + f.y * f.y + f.z * f.z, 0
      );
      
      const currEnergy = this.calculateTotalEnergy(atoms, neighbors, bonds);
      if (Math.abs(currEnergy - prevEnergy) < this.energyTolerance) {
        converged = true;
        break;
      }
      prevEnergy = currEnergy;
      
      const beta = currForceMagSq / (prevForceMagSq + 1e-10);
      
      for (let i = 0; i < n; i++) {
        searchDir[i].x = forces[i].x + beta * searchDir[i].x;
        searchDir[i].y = forces[i].y + beta * searchDir[i].y;
        searchDir[i].z = forces[i].z + beta * searchDir[i].z;
      }
      
      prevForceMagSq = currForceMagSq;
    }
    
    return { converged, iterations: this.maxIterations };
  }

  lineSearch(atoms, forces, searchDir, neighbors, bonds) {
    let step = 0.0001;
    const n = atoms.length;
    
    const origPositions = atoms.map(a => ({ x: a.x, y: a.y, z: a.z }));
    const initialEnergy = this.calculateTotalEnergy(atoms, neighbors, bonds);
    
    for (let i = 0; i < 20; i++) {
      for (let j = 0; j < n; j++) {
        atoms[j].x = origPositions[j].x + step * searchDir[j].x;
        atoms[j].y = origPositions[j].y + step * searchDir[j].y;
        atoms[j].z = origPositions[j].z + step * searchDir[j].z;
      }
      
      const energy = this.calculateTotalEnergy(atoms, neighbors, bonds);
      
      for (let j = 0; j < n; j++) {
        atoms[j].x = origPositions[j].x;
        atoms[j].y = origPositions[j].y;
        atoms[j].z = origPositions[j].z;
      }
      
      if (energy < initialEnergy) {
        return step;
      }
      
      step *= 0.5;
    }
    
    return 0.00001;
  }

  calculateTotalEnergy(atoms, neighbors, bonds) {
    let energy = 0;
    for (let i = 0; i < atoms.length; i++) {
      energy += this.potential.calculateAtomEnergy(i, atoms, neighbors, bonds);
    }
    return energy;
  }
}

class VelocityVerletIntegrator {
  constructor(potential, dt = 0.001) {
    this.potential = potential;
    this.dt = dt;
    this.dtSq = dt * dt;
  }

  calculateForces(atoms, bonds) {
    const forces = atoms.map(() => ({ x: 0, y: 0, z: 0 }));
    const k = 500;
    
    for (const bond of bonds) {
      if (bond.broken) continue;
      
      const i = bond.atom1;
      const j = bond.atom2;
      const a1 = atoms[i];
      const a2 = atoms[j];
      
      const dx = a1.x - a2.x;
      const dy = a1.y - a2.y;
      const dz = a1.z - a2.z;
      const r = Math.sqrt(dx * dx + dy * dy + dz * dz);
      
      if (r < 1e-10) continue;
      
      const r0 = bond.originalLength;
      const forceMag = -k * (r - r0) / r;
      
      const fx = forceMag * dx / r;
      const fy = forceMag * dy / r;
      const fz = forceMag * dz / r;
      
      forces[i].x += fx;
      forces[i].y += fy;
      forces[i].z += fz;
      forces[j].x -= fx;
      forces[j].y -= fy;
      forces[j].z -= fz;
    }
    
    const noise = 0.1;
    for (const f of forces) {
      f.x += (Math.random() - 0.5) * noise;
      f.y += (Math.random() - 0.5) * noise;
      f.z += (Math.random() - 0.5) * noise;
    }
    
    return forces;
  }

  step(atoms, neighbors, bonds, temperature = 300) {
    const n = atoms.length;
    
    let forces = this.calculateForces(atoms, bonds);
    
    for (let i = 0; i < n; i++) {
      const atom = atoms[i];
      if (atom.fixed) continue;
      
      const f = forces[i];
      const mass = MASS_C;
      
      atom.vx += 0.5 * this.dt * f.x / mass;
      atom.vy += 0.5 * this.dt * f.y / mass;
      atom.vz += 0.5 * this.dt * f.z / mass;
      
      atom.x += this.dt * atom.vx;
      atom.y += this.dt * atom.vy;
      atom.z += this.dt * atom.vz;
    }
    
    forces = this.calculateForces(atoms, bonds);
    
    for (let i = 0; i < n; i++) {
      if (atoms[i].fixed) continue;
      
      const f = forces[i];
      const mass = MASS_C;
      
      atoms[i].vx += 0.5 * this.dt * f.x / mass;
      atoms[i].vy += 0.5 * this.dt * f.y / mass;
      atoms[i].vz += 0.5 * this.dt * f.z / mass;
    }
    
    this.velocityRescaling(atoms, temperature);
  }

  velocityRescaling(atoms, targetTemp) {
    const movableAtoms = atoms.filter(a => !a.fixed);
    const n = movableAtoms.length;
    if (n === 0) return;
    
    let kineticEnergy = 0;
    
    for (const atom of movableAtoms) {
      kineticEnergy += 0.5 * MASS_C * (
        atom.vx * atom.vx + atom.vy * atom.vy + atom.vz * atom.vz
      );
    }
    
    const currentTemp = (2 * kineticEnergy) / (3 * n * KB);
    
    if (currentTemp > 0) {
      const scale = Math.sqrt(targetTemp / currentTemp);
      for (const atom of movableAtoms) {
        atom.vx *= scale;
        atom.vy *= scale;
        atom.vz *= scale;
      }
    }
  }
}

class AdvancedCNTSimulation {
  constructor(type = 'armchair', n = 6, length = 12) {
    this.type = type;
    this.n = n;
    this.length = length;
    this.atoms = [];
    this.bonds = [];
    this.neighbors = {};
    
    this.strain = 0;
    this.stress = 0;
    this.potentialEnergy = 0;
    this.kineticEnergy = 0;
    
    this.hasStoneWalesDefect = false;
    this.defectLocation = null;
    this.isBroken = false;
    this.breakPoint = null;
    this.isMelting = false;
    
    this.mode = 'static';
    this.temperature = 300;
    
    this.potential = new AIREBOPotential();
    this.minimizer = new ConjugateGradientMinimizer(this.potential);
    this.integrator = new VelocityVerletIntegrator(this.potential, 0.0005);
    
    this.generateStructure();
    this.buildNeighborList();
  }

  generateStructure() {
    this.atoms = [];
    this.bonds = [];
    
    const a = Math.sqrt(3) * BOND_LENGTH;
    let radius;
    
    if (this.type === 'armchair') {
      radius = (a * this.n) / (2 * Math.PI);
    } else {
      radius = (a * this.n * Math.sqrt(3)) / (2 * Math.PI);
    }
    
    const atomsPerRing = 2 * this.n;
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
          fixed: ring === 0 || ring === numRings - 1
        });
      }
    }
    
    this.generateBonds();
    
    this.radius = radius;
  }

  generateBonds() {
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
            broken: false,
            stoneWales: false
          });
        }
      }
    }
  }

  buildNeighborList() {
    this.neighbors = {};
    for (let i = 0; i < this.atoms.length; i++) {
      this.neighbors[i] = [];
    }
    
    for (const bond of this.bonds) {
      if (!bond.broken) {
        this.neighbors[bond.atom1].push(bond.atom2);
        this.neighbors[bond.atom2].push(bond.atom1);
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
    this.calculateEnergies();
    this.calculateStress();
  }

  staticRelax() {
    this.mode = 'static';
    
    const result = this.minimizer.minimize(
      this.atoms, 
      this.neighbors, 
      this.bonds
    );
    
    this.calculateEnergies();
    this.calculateStress();
    
    return result;
  }

  dynamicStep() {
    this.mode = 'dynamic';
    
    const movableAtoms = this.atoms.filter(a => !a.fixed);
    const movableIndices = this.atoms
      .map((a, i) => a.fixed ? -1 : i)
      .filter(i => i >= 0);
    
    const movableNeighbors = {};
    for (const idx of movableIndices) {
      movableNeighbors[idx] = this.neighbors[idx];
    }
    
    this.integrator.step(
      this.atoms,
      this.neighbors,
      this.bonds,
      this.temperature
    );
    
    this.calculateEnergies();
    this.calculateStress();
    
    this.checkMelting();
    this.checkFracture();
    
    if (!this.hasStoneWalesDefect && Math.random() < 0.001) {
      this.tryStoneWalesTransformation();
    }
  }

  calculateEnergies() {
    this.potentialEnergy = 0;
    this.kineticEnergy = 0;
    
    const k = 500;
    for (const bond of this.bonds) {
      if (bond.broken) continue;
      
      const a1 = this.atoms[bond.atom1];
      const a2 = this.atoms[bond.atom2];
      
      const dx = a1.x - a2.x;
      const dy = a1.y - a2.y;
      const dz = a1.z - a2.z;
      const r = Math.sqrt(dx * dx + dy * dy + dz * dz);
      
      const deltaR = r - bond.originalLength;
      this.potentialEnergy += 0.5 * k * deltaR * deltaR;
    }
    
    for (const atom of this.atoms) {
      this.kineticEnergy += 0.5 * MASS_C * (
        atom.vx * atom.vx + atom.vy * atom.vy + atom.vz * atom.vz
      );
    }
  }

  calculateStress() {
    const Y = this.type === 'armchair' ? 950 : 900;
    
    this.stress = Y * this.strain;
    this.stress = Math.min(this.stress, 150);
    
    if (this.strain > 0.08) {
      this.stress = Math.max(0, this.stress - (this.strain - 0.08) * 600);
    }
    
    const tempFactor = Math.max(0.3, 1 - (this.temperature - 300) / 5000);
    this.stress *= tempFactor;
    
    if (this.hasStoneWalesDefect) {
      this.stress *= 0.85;
    }
  }

  tryStoneWalesTransformation() {
    if (this.strain < 0.08) return false;
    
    const baseProb = 0.0001;
    const tempFactor = Math.exp((this.temperature - 300) / 1000);
    const strainFactor = Math.exp(this.strain * 15);
    const prob = baseProb * tempFactor * strainFactor;
    
    if (Math.random() < prob) {
      this.formStoneWalesDefect();
      return true;
    }
    
    return false;
  }

  formStoneWalesDefect() {
    const eligibleAtoms = this.atoms.filter(a => 
      a.ring > 2 && a.ring < this.length - 2 && !a.fixed
    );
    
    if (eligibleAtoms.length === 0) return;
    
    const centerAtom = eligibleAtoms[Math.floor(Math.random() * eligibleAtoms.length)];
    this.hasStoneWalesDefect = true;
    this.defectLocation = { 
      x: centerAtom.x, 
      y: centerAtom.y, 
      z: centerAtom.z 
    };
    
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

  checkMelting() {
    if (this.temperature > 4500 && !this.isMelting) {
      this.isMelting = true;
    }
  }

  checkFracture() {
    if (this.isBroken) return;
    
    const brokenBonds = this.bonds.filter(b => b.broken).length;
    const totalBonds = this.bonds.length;
    const brokenRatio = brokenBonds / totalBonds;
    
    const fractureStrain = this.hasStoneWalesDefect ? 
      0.12 + Math.random() * 0.05 : 
      0.18 + Math.random() * 0.08;
    
    if (this.strain > fractureStrain || brokenRatio > 0.3) {
      this.isBroken = true;
      this.stress = 0;
      
      const midZ = this.originalLength * (1 + this.strain) * 0.5;
      this.breakPoint = midZ;
      
      for (const bond of this.bonds) {
        const a1 = this.atoms[bond.atom1];
        const a2 = this.atoms[bond.atom2];
        const avgZ = (a1.z + a2.z) / 2;
        
        if (Math.abs(avgZ - midZ) < 0.3) {
          bond.broken = true;
        }
      }
    }
  }

  getAtomPositions() {
    return this.atoms.map(atom => ({
      x: atom.x,
      y: atom.y,
      z: atom.z,
      broken: this.isBroken && Math.abs(atom.z - (this.breakPoint || 0)) < 0.2,
      ring: atom.ring
    }));
  }

  setTemperature(temp) {
    this.temperature = temp;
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
    
    this.atomCache = new Map();
    this.bondPathCache = new Map();
    this.atomTextureCanvas = document.createElement('canvas');
    this.atomTextureSize = 64;
    this.createAtomTextures();
    
    this.lastFrameData = null;
    this.frameCount = 0;
    
    this.setupControls();
  }

  createAtomTextures() {
    const types = ['normal', 'broken', 'defect'];
    const size = this.atomTextureSize;
    
    for (const type of types) {
      const canvas = document.createElement('canvas');
      canvas.width = size;
      canvas.height = size;
      const ctx = canvas.getContext('2d');
      
      const center = size / 2;
      const radius = size * 0.4;
      
      let gradient;
      if (type === 'broken') {
        gradient = ctx.createRadialGradient(center, center, 0, center, center, radius);
        gradient.addColorStop(0, '#ff6666');
        gradient.addColorStop(0.5, '#cc3333');
        gradient.addColorStop(1, '#991111');
      } else if (type === 'defect') {
        gradient = ctx.createRadialGradient(center, center, 0, center, center, radius);
        gradient.addColorStop(0, '#ffaa44');
        gradient.addColorStop(0.5, '#ff7722');
        gradient.addColorStop(1, '#cc4411');
      } else {
        gradient = ctx.createRadialGradient(center, center, 0, center, center, radius);
        gradient.addColorStop(0, '#66ccff');
        gradient.addColorStop(0.5, '#3399cc');
        gradient.addColorStop(1, '#1a6699');
      }
      
      ctx.fillStyle = gradient;
      ctx.beginPath();
      ctx.arc(center, center, radius, 0, Math.PI * 2);
      ctx.fill();
      
      ctx.fillStyle = 'rgba(255, 255, 255, 0.4)';
      ctx.beginPath();
      ctx.arc(center - radius * 0.3, center - radius * 0.3, radius * 0.3, 0, Math.PI * 2);
      ctx.fill();
      
      this.atomCache.set(type, canvas);
    }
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
    this.frameCount++;
    
    ctx.fillStyle = '#0d0d1a';
    ctx.fillRect(0, 0, this.width, this.height);
    
    this.drawGrid();
    
    if (!cnt) return;
    
    if (this.autoRotate) {
      this.camera.rotationY += 0.003;
    }
    
    const atoms = cnt.getAtomPositions();
    const bonds = cnt.bonds;
    
    const atomPositions = new Float32Array(atoms.length * 3);
    for (let i = 0; i < atoms.length; i++) {
      atomPositions[i * 3] = atoms[i].x;
      atomPositions[i * 3 + 1] = atoms[i].y;
      atomPositions[i * 3 + 2] = atoms[i].z;
    }
    
    const renderData = this.batchProject(atomPositions, atoms.length);
    
    const bondRenderData = [];
    for (const bond of bonds) {
      const i1 = bond.atom1;
      const i2 = bond.atom2;
      const p1 = {
        x: renderData.positions[i1 * 2],
        y: renderData.positions[i1 * 2 + 1],
        z: renderData.zValues[i1],
        scale: renderData.scales[i1]
      };
      const p2 = {
        x: renderData.positions[i2 * 2],
        y: renderData.positions[i2 * 2 + 1],
        z: renderData.zValues[i2],
        scale: renderData.scales[i2]
      };
      
      bondRenderData.push({
        z: (p1.z + p2.z) / 2,
        p1, p2,
        broken: bond.broken,
        stoneWales: bond.stoneWales
      });
    }
    
    bondRenderData.sort((a, b) => b.z - a.z);
    this.drawBondsInstanced(bondRenderData);
    
    const atomRenderData = [];
    for (let i = 0; i < atoms.length; i++) {
      atomRenderData.push({
        x: renderData.positions[i * 2],
        y: renderData.positions[i * 2 + 1],
        z: renderData.zValues[i],
        scale: renderData.scales[i],
        broken: atoms[i].broken
      });
    }
    
    const zOrder = new Int32Array(atoms.length);
    for (let i = 0; i < atoms.length; i++) zOrder[i] = i;
    zOrder.sort((a, b) => renderData.zValues[b] - renderData.zValues[a]);
    
    this.drawAtomsInstanced(atomRenderData, zOrder);
    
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

  batchProject(positions, count) {
    const cosX = Math.cos(this.camera.rotationX);
    const sinX = Math.sin(this.camera.rotationX);
    const cosY = Math.cos(this.camera.rotationY);
    const sinY = Math.sin(this.camera.rotationY);
    
    const resultPositions = new Float32Array(count * 2);
    const zValues = new Float32Array(count);
    const scales = new Float32Array(count);
    
    for (let i = 0; i < count; i++) {
      const x = positions[i * 3];
      const y = positions[i * 3 + 1];
      const z = positions[i * 3 + 2];
      
      let x1 = x * cosY - z * sinY;
      let z1 = x * sinY + z * cosY;
      let y1 = y * cosX - z1 * sinX;
      let z2 = y * sinX + z1 * cosX;
      
      const scale = this.camera.zoom / (z2 + 10);
      
      resultPositions[i * 2] = this.width / 2 + x1 * scale;
      resultPositions[i * 2 + 1] = this.height / 2 + y1 * scale;
      zValues[i] = z2;
      scales[i] = scale;
    }
    
    return { positions: resultPositions, zValues, scales };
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

  drawBondsInstanced(bondData) {
    const ctx = this.ctx;
    
    ctx.strokeStyle = '#4a90a4';
    ctx.lineWidth = 2;
    ctx.beginPath();
    for (const bond of bondData) {
      if (bond.broken || bond.stoneWales) continue;
      ctx.moveTo(bond.p1.x, bond.p1.y);
      ctx.lineTo(bond.p2.x, bond.p2.y);
    }
    ctx.stroke();
    
    ctx.strokeStyle = '#ff5722';
    ctx.lineWidth = 3;
    ctx.beginPath();
    for (const bond of bondData) {
      if (bond.broken || !bond.stoneWales) continue;
      ctx.moveTo(bond.p1.x, bond.p1.y);
      ctx.lineTo(bond.p2.x, bond.p2.y);
    }
    ctx.stroke();
    
    ctx.strokeStyle = 'rgba(255, 100, 100, 0.3)';
    ctx.setLineDash([5, 5]);
    ctx.lineWidth = 2;
    ctx.beginPath();
    for (const bond of bondData) {
      if (!bond.broken) continue;
      ctx.moveTo(bond.p1.x, bond.p1.y);
      ctx.lineTo(bond.p2.x, bond.p2.y);
    }
    ctx.stroke();
    ctx.setLineDash([]);
  }

  drawAtomsInstanced(atomData, zOrder) {
    const ctx = this.ctx;
    const textureSize = this.atomTextureSize;
    
    const normalAtoms = [];
    const brokenAtoms = [];
    
    for (const idx of zOrder) {
      const atom = atomData[idx];
      if (atom.broken) {
        brokenAtoms.push(atom);
      } else {
        normalAtoms.push(atom);
      }
    }
    
    const normalTexture = this.atomCache.get('normal');
    for (const atom of normalAtoms) {
      const size = Math.max(6, 24 * atom.scale / 2);
      ctx.drawImage(
        normalTexture,
        atom.x - size / 2,
        atom.y - size / 2,
        size,
        size
      );
    }
    
    const brokenTexture = this.atomCache.get('broken');
    for (const atom of brokenAtoms) {
      const size = Math.max(6, 24 * atom.scale / 2);
      ctx.drawImage(
        brokenTexture,
        atom.x - size / 2,
        atom.y - size / 2,
        size,
        size
      );
    }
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

if (typeof module !== 'undefined' && module.exports) {
  module.exports = {
    AIREBOPotential,
    ConjugateGradientMinimizer,
    VelocityVerletIntegrator,
    AdvancedCNTSimulation,
    CNT3DVisualizer,
    StressStrainChart
  };
}
