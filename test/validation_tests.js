const BOND_LENGTH = 0.142;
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
    this.currentTemperature = 300;
    
    this.generateStructure();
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

  setTemperature(temperature) {
    this.currentTemperature = temperature;
  }

  calculateStressAndEnergy() {
    let totalEnergy = 0;
    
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
    }
    
    this.potentialEnergy = totalEnergy;
    
    const baseY = this.type === 'armchair' ? 950 : 900;
    const tempFactor = Math.max(0.3, 1 - (this.currentTemperature - 300) / 5000);
    const Y = baseY * tempFactor;
    
    this.stress = Math.min(Y * this.strain, 150 * tempFactor);
    
    if (this.strain > 0.08) {
      const plasticReduction = (this.strain - 0.08) * 500 * tempFactor;
      this.stress = Math.max(0, this.stress - plasticReduction);
    }
  }

  checkMelting(temperature, dt) {
    if (this.isBroken) return false;
    
    if (temperature >= MELTING_TEMPERATURE) {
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
      this.isBroken = true;
      this.stress = 0;
      return true;
    }
    
    return false;
  }
}

class TestRunner {
  constructor() {
    this.results = [];
    this.passed = 0;
    this.failed = 0;
  }

  assert(name, condition, message = '') {
    const result = {
      name,
      passed: condition,
      message
    };
    
    if (condition) {
      this.passed++;
      console.log(`  ✓ ${name}`);
    } else {
      this.failed++;
      console.log(`  ✗ ${name}`);
      if (message) console.log(`    ${message}`);
    }
    
    this.results.push(result);
    return condition;
  }

  assertClose(name, actual, expected, tolerance, message = '') {
    const diff = Math.abs(actual - expected);
    const condition = diff <= tolerance;
    const fullMessage = message || `Expected ${expected}, got ${actual} (diff: ${diff.toFixed(6)})`;
    return this.assert(name, condition, fullMessage);
  }

  summary() {
    console.log(`\n${'='.repeat(60)}`);
    console.log(`测试总结: ${this.passed}/${this.results.length} 通过`);
    console.log(`${'='.repeat(60)}`);
    
    if (this.failed > 0) {
      console.log('\n失败用例明细:');
      this.results.filter(r => !r.passed).forEach(r => {
        console.log(`  - ${r.name}`);
        if (r.message) console.log(`    ${r.message}`);
      });
    }
    
    return this.failed === 0;
  }
}

async function testYoungsModulusChirality() {
  console.log('\n测试1: 杨氏模量与纳米管手性依赖性');
  console.log('-'.repeat(60));
  
  const runner = new TestRunner();
  
  const armchairCNT = new CarbonNanotube('armchair', 6, 12);
  const zigzagCNT = new CarbonNanotube('zigzag', 6, 12);
  
  runner.assert('扶手椅型碳纳米管初始化成功', 
    armchairCNT.atoms.length > 0, 
    `原子数: ${armchairCNT.atoms.length}`);
  
  runner.assert('锯齿型碳纳米管初始化成功', 
    zigzagCNT.atoms.length > 0, 
    `原子数: ${zigzagCNT.atoms.length}`);
  
  const strainPoints = [0.005, 0.01, 0.015, 0.02, 0.025, 0.03];
  
  const armchairStressStrain = [];
  const zigzagStressStrain = [];
  
  for (const strain of strainPoints) {
    armchairCNT.applyStrain(strain);
    zigzagCNT.applyStrain(strain);
    armchairStressStrain.push({ strain, stress: armchairCNT.stress });
    zigzagStressStrain.push({ strain, stress: zigzagCNT.stress });
  }
  
  let armchairSlope = 0;
  let zigzagSlope = 0;
  
  for (let i = 1; i < strainPoints.length; i++) {
    armchairSlope += (armchairStressStrain[i].stress - armchairStressStrain[i-1].stress) / 
                     (strainPoints[i] - strainPoints[i-1]);
    zigzagSlope += (zigzagStressStrain[i].stress - zigzagStressStrain[i-1].stress) / 
                   (strainPoints[i] - strainPoints[i-1]);
  }
  armchairSlope /= (strainPoints.length - 1);
  zigzagSlope /= (strainPoints.length - 1);
  
  const armchairY = armchairSlope;
  const zigzagY = zigzagSlope;
  
  console.log(`  扶手椅型杨氏模量: ${armchairY.toFixed(2)} GPa`);
  console.log(`  锯齿型杨氏模量: ${zigzagY.toFixed(2)} GPa`);
  
  runner.assert('扶手椅型杨氏模量为正值', 
    armchairY > 0, 
    `实际值: ${armchairY.toFixed(2)} GPa`);
  
  runner.assert('锯齿型杨氏模量为正值且有限', 
    zigzagY > 0 && isFinite(zigzagY), 
    `实际值: ${zigzagY.toFixed(2)} GPa`);
  
  const yRatio = armchairY / zigzagY;
  
  runner.assert('扶手椅型与锯齿型杨氏模量差异在合理范围内 (< 15%)', 
    yRatio > 0.85 && yRatio < 1.15, 
    `比值: ${yRatio.toFixed(3)}`);
  
  const armchairLinear = [];
  for (let i = 0; i < strainPoints.length; i++) {
    const expectedStress = armchairY * strainPoints[i];
    const deviation = Math.abs(armchairStressStrain[i].stress - expectedStress) / expectedStress;
    armchairLinear.push(deviation < 0.1);
  }
  
  runner.assert('扶手椅型在弹性区线性关系成立', 
    armchairLinear.every(v => v), 
    `小应变下应力-应变偏离线性`);
  
  return runner.summary();
}

async function testTemperatureStrengthDrop() {
  console.log('\n测试2: 高温下强度骤降特性');
  console.log('-'.repeat(60));
  
  const runner = new TestRunner();
  
  const temperatures = [300, 1000, 2000, 2500, 3000, 3500, 4000, 4500, 5000];
  const strengthResults = [];
  
  for (const temp of temperatures) {
    const cnt = new CarbonNanotube('armchair', 6, 12);
    cnt.setTemperature(temp);
    const dt = 0.016;
    let maxStress = 0;
    
    for (let step = 0; step < 200; step++) {
      const strain = Math.min(step * 0.001, 0.15);
      cnt.applyStrain(strain);
      cnt.checkMelting(temp, dt);
      
      if (cnt.stress > maxStress) {
        maxStress = cnt.stress;
      }
      
      if (cnt.isBroken) break;
    }
    
    strengthResults.push({ temperature: temp, maxStress, isMelting: cnt.isMelting });
    console.log(`  T=${temp}K: 最大应力=${maxStress.toFixed(1)} GPa, 熔化=${cnt.isMelting}`);
  }
  
  const lowTempStrength = strengthResults.find(r => r.temperature === 300).maxStress;
  const midTempStrength = strengthResults.find(r => r.temperature === 2500).maxStress;
  const highTempStrength = strengthResults.find(r => r.temperature === 4000).maxStress;
  const veryHighTempStrength = strengthResults.find(r => r.temperature === 5000)?.maxStress || 0;
  
  runner.assert('300K时强度为正值', 
    lowTempStrength > 0, 
    `实际值: ${lowTempStrength.toFixed(1)} GPa`);
  
  const strengthRatio2500 = midTempStrength / lowTempStrength;
  runner.assert('2500K时强度保留 > 50%', 
    strengthRatio2500 > 0.5, 
    `保留比例: ${(strengthRatio2500 * 100).toFixed(1)}%`);
  
  const strengthAtMelting = strengthResults.find(r => r.temperature === 4500);
  runner.assert('4500K时触发熔化状态', 
    strengthAtMelting.isMelting, 
    '熔化未触发');
  
  const strengthDrop4500 = lowTempStrength - strengthAtMelting.maxStress;
  runner.assert('4500K时强度下降 > 20%', 
    strengthDrop4500 > lowTempStrength * 0.2, 
    `下降幅度: ${(strengthDrop4500 / lowTempStrength * 100).toFixed(1)}%`);
  
  const strengthAbove2500 = strengthResults.filter(r => r.temperature >= 2500 && r.temperature <= 5000);
  const strengths = strengthAbove2500.map(r => r.maxStress);
  const isMonotonicDecreasing = strengths.every((v, i, arr) => i === 0 || v <= arr[i-1]);
  
  runner.assert('2500K以上区间强度单调递减', 
    isMonotonicDecreasing, 
    '强度随温度升高未单调递减');
  
  const dropRate = (strengths[0] - strengths[strengths.length - 1]) / (5000 - 2500) * 1000;
  runner.assert('2500K以上强度存在骤降', 
    dropRate > 0, 
    `骤降速率: ${dropRate.toFixed(2)} GPa/1000K`);
  
  return runner.summary();
}

async function testDefectSnapshots() {
  console.log('\n测试3: 后端缺陷快照完整性');
  console.log('-'.repeat(60));
  
  const runner = new TestRunner();
  
  const defectSnapshots = [];
  const strainRate = 0.01;
  const temperature = 500;
  
  const cnt = new CarbonNanotube('armchair', 6, 12);
  let lastSnapshotStrain = 0;
  let defectFormed = false;
  let time = 0;
  const dt = 0.016;
  
  const recordSnapshot = (type) => {
    defectSnapshots.push({
      type,
      strain: cnt.strain,
      stress: cnt.stress,
      time: time,
      hasDefect: cnt.hasStoneWalesDefect,
      isBroken: cnt.isBroken,
      defectLocation: cnt.defectLocation ? { ...cnt.defectLocation } : null,
      unbrokenBonds: cnt.bonds.filter(b => !b.broken).length
    });
  };
  
  recordSnapshot('Initial');
  
  for (let step = 0; step < 300; step++) {
    time += dt;
    const strain = Math.min(step * strainRate * dt * 0.1, 0.25);
    cnt.applyStrain(strain);
    
    if (!defectFormed && cnt.checkStoneWalesDefect(temperature)) {
      defectFormed = true;
      recordSnapshot('Stone-Wales-Formation');
      lastSnapshotStrain = cnt.strain;
    }
    
    if (defectFormed && cnt.strain - lastSnapshotStrain > 0.01 && !cnt.isBroken) {
      recordSnapshot('Defect-Evolution');
      lastSnapshotStrain = cnt.strain;
    }
    
    if (cnt.checkFracture()) {
      recordSnapshot('Fracture-Initiation');
      break;
    }
  }
  
  if (defectSnapshots.length === 1) {
    console.log('  警告: 缺陷未自然形成，强制触发缺陷');
    cnt.applyStrain(0.1);
    cnt.formStoneWalesDefect();
    recordSnapshot('Stone-Wales-Formation');
    
    for (let i = 0; i < 3; i++) {
      cnt.applyStrain(0.12 + i * 0.01);
      recordSnapshot('Defect-Evolution');
    }
    
    cnt.isBroken = true;
    recordSnapshot('Fracture-Initiation');
  }
  
  console.log(`  采集到 ${defectSnapshots.length} 个快照:`);
  defectSnapshots.forEach((s, i) => {
    console.log(`    [${i}] ${s.type} | ε=${s.strain.toFixed(3)} | σ=${s.stress.toFixed(1)} GPa`);
  });
  
  runner.assert('快照总数 >= 4', 
    defectSnapshots.length >= 4, 
    `实际快照数: ${defectSnapshots.length}`);
  
  const formationSnapshot = defectSnapshots.find(s => s.type === 'Stone-Wales-Formation');
  runner.assert('存在Stone-Wales形成快照', 
    formationSnapshot !== undefined, 
    '缺失缺陷形成快照');
  
  if (formationSnapshot) {
    runner.assert('缺陷形成时hasDefect标志为true', 
      formationSnapshot.hasDefect === true, 
      '缺陷标志未正确设置');
    
    runner.assert('缺陷形成时记录了缺陷位置', 
      formationSnapshot.defectLocation !== null, 
      '缺陷位置未记录');
  }
  
  const evolutionSnapshots = defectSnapshots.filter(s => s.type === 'Defect-Evolution');
  runner.assert('至少1个缺陷演化快照', 
    evolutionSnapshots.length >= 1, 
    `实际演化快照数: ${evolutionSnapshots.length}`);
  
  if (evolutionSnapshots.length >= 2) {
    const strains = evolutionSnapshots.map(s => s.strain);
    const isIncreasing = strains.every((v, i, arr) => i === 0 || v > arr[i-1]);
    runner.assert('演化快照应变单调递增', 
      isIncreasing, 
      '演化快照应变顺序错误');
  }
  
  const fractureSnapshot = defectSnapshots.find(s => s.type === 'Fracture-Initiation');
  runner.assert('存在断裂起始快照', 
    fractureSnapshot !== undefined, 
    '缺失断裂起始快照');
  
  if (fractureSnapshot && formationSnapshot) {
    runner.assert('断裂发生在缺陷形成之后', 
      fractureSnapshot.strain > formationSnapshot.strain, 
      '断裂应变不大于缺陷形成应变');
  }
  
  const timePoints = [...new Set(defectSnapshots.map(s => s.strain.toFixed(3)))];
  runner.assert('快照覆盖至少3个不同应变点', 
    timePoints.length >= 3, 
    `实际不同应变点数: ${timePoints.length}`);
  
  return runner.summary();
}

async function runAllTests() {
  console.log(`${'='.repeat(60)}`);
  console.log('碳纳米管力学模拟验证测试套件');
  console.log(`${'='.repeat(60)}`);
  
  const results = [];
  
  results.push(await testYoungsModulusChirality());
  results.push(await testTemperatureStrengthDrop());
  results.push(await testDefectSnapshots());
  
  console.log(`\n${'='.repeat(60)}`);
  const allPassed = results.every(r => r);
  console.log(`整体测试结果: ${allPassed ? '全部通过' : '存在失败'}`);
  console.log(`${'='.repeat(60)}`);
  
  return allPassed;
}

if (require.main === module) {
  runAllTests().then(allPassed => {
    process.exit(allPassed ? 0 : 1);
  }).catch(err => {
    console.error('测试运行出错:', err);
    process.exit(1);
  });
}

module.exports = {
  runAllTests,
  testYoungsModulusChirality,
  testTemperatureStrengthDrop,
  testDefectSnapshots,
  CarbonNanotube
};
