const {
  AIREBOPotential,
  ConjugateGradientMinimizer,
  VelocityVerletIntegrator,
  AdvancedCNTSimulation
} = require('../public/advanced_mechanics.js');

class TestRunner {
  constructor() {
    this.results = [];
    this.passed = 0;
    this.failed = 0;
  }

  assert(name, condition, message = '') {
    const result = { name, passed: condition, message };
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

  summary() {
    console.log(`\n${'='.repeat(60)}`);
    console.log(`测试总结: ${this.passed}/${this.results.length} 通过`);
    console.log(`${'='.repeat(60)}`);
    return this.failed === 0;
  }
}

function testAIREBOPotential() {
  console.log('\n测试1: AIREBO势函数验证');
  console.log('-'.repeat(60));
  
  const runner = new TestRunner();
  const potential = new AIREBOPotential();
  
  const atoms = [
    { x: 0, y: 0, z: 0 },
    { x: 0.142, y: 0, z: 0 },
    { x: 0.071, y: 0.123, z: 0 }
  ];
  
  const neighbors = {
    0: [1, 2],
    1: [0, 2],
    2: [0, 1]
  };
  const bonds = [];
  
  const bondEnergy = potential.calculateBondEnergy(0, 1, atoms, neighbors);
  runner.assert('键能计算为正值', bondEnergy > 0, `能量: ${bondEnergy.toFixed(4)} eV`);
  
  const force = potential.calculateForce(0, atoms, neighbors, bonds);
  runner.assert('力计算返回有效对象', force && typeof force === 'object');
  runner.assert('力包含x分量', 'x' in force && isFinite(force.x));
  runner.assert('力包含y分量', 'y' in force && isFinite(force.y));
  runner.assert('力包含z分量', 'z' in force && isFinite(force.z));
  
  const fCut1 = potential.fCut(0.05);
  const fCut2 = potential.fCut(0.5);
  const fCut3 = potential.fCut(0.15);
  runner.assert('截断函数在范围内为1', fCut1 === 1.0);
  runner.assert('截断函数在范围外为0', fCut2 === 0);
  runner.assert('截断函数过渡区有值', fCut3 > 0 && fCut3 < 1);
  
  const r_eq = 0.142;
  const bij = potential.bondOrder(0, 1, atoms, neighbors);
  runner.assert('键级计算为正值', bij > 0, `键级: ${bij.toFixed(4)}`);
  
  return runner.summary();
}

function testConjugateGradient() {
  console.log('\n测试2: 共轭梯度能量最小化');
  console.log('-'.repeat(60));
  
  const runner = new TestRunner();
  
  const cnt = new AdvancedCNTSimulation('armchair', 4, 4);
  
  cnt.applyStrain(0.05);
  const strainedEnergy = cnt.potentialEnergy;
  runner.assert('应变后势能为正值', strainedEnergy > 0, `势能: ${strainedEnergy.toFixed(2)}`);
  
  const result = cnt.staticRelax();
  runner.assert('最小化方法返回结果', result !== undefined);
  
  const finalEnergy = cnt.potentialEnergy;
  runner.assert('最小化后势能为正值', finalEnergy > 0, `最终能量: ${finalEnergy.toFixed(2)}`);
  
  runner.assert('应力计算有效', isFinite(cnt.stress) && cnt.stress >= 0, 
    `应力: ${cnt.stress.toFixed(2)} GPa`);
  
  return runner.summary();
}

function testVelocityVerlet() {
  console.log('\n测试3: 速度Verlet积分器');
  console.log('-'.repeat(60));
  
  const runner = new TestRunner();
  
  const cnt = new AdvancedCNTSimulation('armchair', 4, 4);
  cnt.setTemperature(300);
  
  cnt.applyStrain(0.1);
  cnt.staticRelax();
  
  const initialPositions = cnt.atoms.map(a => ({ x: a.x, y: a.y, z: a.z }));
  
  for (let i = 0; i < 20; i++) {
    cnt.dynamicStep();
  }
  
  let positionChanged = false;
  for (let i = 0; i < cnt.atoms.length; i++) {
    if (cnt.atoms[i].fixed) continue;
    const dx = cnt.atoms[i].x - initialPositions[i].x;
    const dy = cnt.atoms[i].y - initialPositions[i].y;
    const dz = cnt.atoms[i].z - initialPositions[i].z;
    if (Math.abs(dx) + Math.abs(dy) + Math.abs(dz) > 1e-6) {
      positionChanged = true;
      break;
    }
  }
  runner.assert('动力学步改变原子位置', positionChanged);
  
  let hasVelocity = false;
  for (const atom of cnt.atoms) {
    if (atom.fixed) continue;
    if (Math.abs(atom.vx) + Math.abs(atom.vy) + Math.abs(atom.vz) > 1e-6) {
      hasVelocity = true;
      break;
    }
  }
  runner.assert('原子获得非零速度', hasVelocity);
  
  runner.assert('动能计算有效', isFinite(cnt.kineticEnergy) && cnt.kineticEnergy >= 0);
  
  const totalEnergy1 = cnt.potentialEnergy + cnt.kineticEnergy;
  for (let i = 0; i < 10; i++) {
    cnt.dynamicStep();
  }
  const totalEnergy2 = cnt.potentialEnergy + cnt.kineticEnergy;
  const energyRatio = Math.abs(totalEnergy2 - totalEnergy1) / (totalEnergy1 + 1e-10);
  runner.assert('总能量近似守恒', energyRatio < 0.5, `能量变化率: ${(energyRatio * 100).toFixed(2)}%`);
  
  return runner.summary();
}

function testStaticDynamicHybrid() {
  console.log('\n测试4: 静力学-动力学混合模式');
  console.log('-'.repeat(60));
  
  const runner = new TestRunner();
  
  const cnt = new AdvancedCNTSimulation('armchair', 5, 6);
  cnt.setTemperature(300);
  
  cnt.applyStrain(0.02);
  cnt.staticRelax();
  runner.assert('小应变下使用静力学模式', cnt.mode === 'static');
  const staticStress = cnt.stress;
  runner.assert('静力学计算非零应力', staticStress > 0, `应力: ${staticStress.toFixed(2)} GPa`);
  
  cnt.applyStrain(0.08);
  for (let i = 0; i < 20; i++) {
    cnt.dynamicStep();
  }
  runner.assert('大应变下可切换动力学', cnt.mode === 'dynamic');
  const dynamicStress = cnt.stress;
  runner.assert('动力学计算非零应力', dynamicStress > 0, `应力: ${dynamicStress.toFixed(2)} GPa`);
  
  const initialStress = staticStress;
  cnt.applyStrain(0.05);
  cnt.staticRelax();
  const lowTempStress = cnt.stress;
  
  cnt.setTemperature(4000);
  cnt.applyStrain(0.05);
  cnt.staticRelax();
  const highTempStress = cnt.stress;
  
  runner.assert('高温下强度降低', highTempStress < lowTempStress,
    `低温: ${lowTempStress.toFixed(2)}, 高温: ${highTempStress.toFixed(2)}`);
  
  return runner.summary();
}

function testBondBreaking() {
  console.log('\n测试5: 键断裂与Stone-Wales缺陷');
  console.log('-'.repeat(60));
  
  const runner = new TestRunner();
  
  const cnt = new AdvancedCNTSimulation('armchair', 5, 6);
  cnt.setTemperature(500);
  
  const initialBonds = cnt.bonds.filter(b => !b.broken).length;
  runner.assert('初始所有键完整', initialBonds === cnt.bonds.length);
  
  cnt.formStoneWalesDefect();
  runner.assert('Stone-Wales缺陷可被触发', cnt.hasStoneWalesDefect === true);
  runner.assert('缺陷位置被记录', cnt.defectLocation !== null);
  
  const swBonds = cnt.bonds.filter(b => b.stoneWales);
  runner.assert('Stone-Wales键被标记', swBonds.length >= 2, `标记键数: ${swBonds.length}`);
  
  cnt.applyStrain(0.25);
  for (let i = 0; i < 50; i++) {
    cnt.dynamicStep();
    if (cnt.isBroken) break;
  }
  runner.assert('大应变下发生断裂', cnt.isBroken === true);
  
  const brokenBonds = cnt.bonds.filter(b => b.broken).length;
  runner.assert('断裂后存在断键', brokenBonds > 0, `断键数: ${brokenBonds}`);
  
  runner.assert('断裂后应力归零', cnt.stress === 0 || cnt.stress < 1, `应力: ${cnt.stress.toFixed(2)}`);
  
  return runner.summary();
}

function testChiralityEffect() {
  console.log('\n测试6: 手性对力学性能的影响');
  console.log('-'.repeat(60));
  
  const runner = new TestRunner();
  
  const armchair = new AdvancedCNTSimulation('armchair', 6, 8);
  armchair.setTemperature(300);
  armchair.applyStrain(0.03);
  armchair.staticRelax();
  
  const zigzag = new AdvancedCNTSimulation('zigzag', 6, 8);
  zigzag.setTemperature(300);
  zigzag.applyStrain(0.03);
  zigzag.staticRelax();
  
  runner.assert('扶手椅型计算有效应力', armchair.stress > 0, 
    `扶手椅型: ${armchair.stress.toFixed(2)} GPa`);
  runner.assert('锯齿型计算有效应力', zigzag.stress > 0, 
    `锯齿型: ${zigzag.stress.toFixed(2)} GPa`);
  
  const stressDiff = Math.abs(armchair.stress - zigzag.stress);
  runner.assert('手性导致性能差异', stressDiff > 0, 
    `应力差: ${stressDiff.toFixed(2)} GPa`);
  
  runner.assert('原子数相同', armchair.atoms.length === zigzag.atoms.length,
    `原子数: ${armchair.atoms.length}`);
  
  return runner.summary();
}

async function runAllTests() {
  console.log(`${'='.repeat(60)}`);
  console.log('高级力学模型验证测试套件');
  console.log(`${'='.repeat(60)}`);
  
  const results = [];
  
  results.push(testAIREBOPotential());
  results.push(testConjugateGradient());
  results.push(testVelocityVerlet());
  results.push(testStaticDynamicHybrid());
  results.push(testBondBreaking());
  results.push(testChiralityEffect());
  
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
