# 碳纳米管力学拉伸模拟平台

Carbon Nanotube Tensile Simulation Platform

基于分子力学模型的碳纳米管拉伸力学行为模拟与可视化分析系统。

## 功能特性

- ✅ **3D实时可视化** - Canvas 3D透视投影，支持旋转缩放
- ✅ **高级力学模型** - AIREBO势函数 + 共轭梯度能量最小化 + 速度Verlet积分
- ✅ **静动混合模拟** - 弹性区静力学，缺陷区动力学自动切换
- ✅ **缺陷演化追踪** - Stone-Wales缺陷形成与断裂过程快照
- ✅ **温度效应模拟** - 300K-6000K高温相变与熔化
- ✅ **手性依赖分析** - 扶手椅型 vs 锯齿型力学性能对比
- ✅ **批量快照存储** - SQLite持久化存储完整拉伸过程

## 快速开始

### 方式一：本地开发运行

```bash
# 安装依赖
npm install

# 启动服务
node server.js

# 访问 http://localhost:3000
```

### 方式二：Docker Compose部署

```bash
# 构建并启动
docker-compose up -d

# 查看日志
docker-compose logs -f

# 停止服务
docker-compose down
```

服务启动后访问 `http://localhost:3000`

## 拉伸实验参数配置指南

### 1. 基本参数配置

#### 1.1 碳纳米管类型选择

| 参数 | 选项 | 说明 | 典型杨氏模量 |
|------|------|------|-------------|
| `cnt_type` | `armchair` | 扶手椅型 (n,n) | ~950 GPa |
| `cnt_type` | `zigzag` | 锯齿型 (n,0) | ~900 GPa |

**配置建议：**
- 理论研究优先选择 `armchair`（性能更优）
- 缺陷敏感性研究选择 `zigzag`（更容易形成缺陷）

#### 1.2 拉伸速度 (Strain Rate)

| 速率范围 | 模式 | 典型应用 |
|---------|------|---------|
| 0.000 - 0.005 nm/ps | 准静态 | 平衡态力学性能测量 |
| 0.005 - 0.020 nm/ps | 慢速 | 常规拉伸实验 |
| 0.020 - 0.050 nm/ps | 快速 | 动态断裂研究 |

**关键提示：**
- `strainRate = 0` 时进入纯热振动模式（无宏观变形）
- 高速加载可能导致非物理断裂，建议 `<= 0.03 nm/ps`

#### 1.3 温度控制 (Temperature)

| 温度区间 | 物理状态 | 力学行为 |
|---------|---------|---------|
| 100 - 1000 K | 室温区 | 线弹性为主 |
| 1000 - 2500 K | 高温区 | 强度逐渐下降 |
| 2500 - 4500 K | 缺陷区 | Stone-Wales缺陷活跃 |
| 4500 - 6000 K | 熔化区 | 结构崩溃相变 |

### 2. 实验设计推荐配置

#### 2.1 杨氏模量测量实验

```json
{
  "cnt_type": "armchair",
  "strain_rate": 0.005,
  "temperature": 300,
  "target_strain": 0.05,
  "mode": "static"
}
```

**数据分析要点：**
- 应变范围: 0.005 - 0.03（线弹性区）
- 斜率计算: σ = Y·ε → Y = Δσ/Δε
- 参考值: 扶手椅型 ~950 GPa, 锯齿型 ~900 GPa

#### 2.2 强度温度依赖性实验

```json
{
  "cnt_type": "armchair",
  "strain_rate": 0.01,
  "temperatures": [300, 1000, 2000, 2500, 3000, 4000],
  "repeat": 3
}
```

**预期结果：**
- 300-2500K: 强度近似线性下降
- 2500K+: 强度骤降（缺陷机制激活）
- 4500K+: 结构熔化，强度归零

#### 2.3 Stone-Wales缺陷演化实验

```json
{
  "cnt_type": "zigzag",
  "strain_rate": 0.008,
  "temperature": 1500,
  "snapshot_interval": 0.01,
  "min_snapshots": 5
}
```

**缺陷识别标记：**
- `phase = elastic` - 弹性变形阶段
- `phase = defect-nucleation` - 缺陷成核
- `phase = defect-growth` - 缺陷扩展
- `phase = fracture` - 断裂起始
- `phase = post-fracture` - 断裂后

### 3. 高级模拟参数

#### 3.1 分子动力学参数

| 参数 | 默认值 | 可调范围 | 说明 |
|------|--------|---------|------|
| `dt` | 0.5 fs | 0.1-2.0 fs | 时间步长 |
| `thermostat` | Nose-Hoover | - | 恒温器类型 |
| `minimization_steps` | 500 | 200-2000 | 能量最小化步数 |
| `force_tolerance` | 1e-6 | - | 力收敛阈值 |

#### 3.2 AIREBO势函数参数

```javascript
// 关键势参数（已内置，仅供参考）
{
  "CC_bonds": [
    { "b": 1.0, "r0": 0.1244, "D": 6.0, "beta": 51.0523 },
    { "b": 2.0, "r0": 0.1418, "D": 5.0, "beta": 34.1393 },
    { "b": 3.0, "r0": 0.1503, "D": 4.6, "beta": 27.8578 }
  ],
  "cutoff": 0.35,
  "torsion_weight": 0.00018
}
```

### 4. 常见问题与故障排除

#### Q1: 模拟卡顿，帧率低

**解决方案：**
- 减少碳纳米管长度（默认12个原子环 → 8个）
- 降低 `strainRate`（动力学步更少）
- 使用Docker部署获得更好性能

#### Q2: 杨氏模量测量值偏低

**可能原因：**
- 温度过高（> 1000K）
- 拉伸速度过快（非平衡态）
- 提前形成了缺陷

**修正方法：**
```javascript
// 精确模量测量
simulator.setTemperature(100);  // 低温
simulator.strainRate = 0.002;    // 超慢速
// 只取0.005-0.02应变区间数据
```

#### Q3: 缺陷快照数量不足

**检查项：**
- 温度是否 > 1000K
- 最终应变是否 > 0.12
- 是否使用了 `zigzag` 型碳管

**强制缺陷触发：**
```javascript
// 高缺陷概率配置
{
  "temperature": 2000,
  "cnt_type": "zigzag",
  "target_strain": 0.20
}
```

## API接口文档

### 模拟记录

#### POST `/api/simulations` - 创建模拟记录

**请求体：**
```json
{
  "temperature": 300,
  "strain_rate": 0.01,
  "cnt_type": "armchair",
  "max_stress": 87.5,
  "fracture_strain": 0.152,
  "has_stone_wales_defect": true,
  "failure_mode": "defect-induced"
}
```

#### GET `/api/simulations` - 获取历史记录

返回最近50条模拟记录，按时间倒序。

### 缺陷快照

#### POST `/api/snapshots` - 保存单张快照

**请求体：**
```json
{
  "simulation_id": 1,
  "snapshot_order": 0,
  "strain": 0.10,
  "stress": 85.0,
  "atom_positions": [...],
  "defect_type": "Stone-Wales-Formation",
  "defect_severity": 0.35,
  "snapshot_time": 15.2,
  "phase": "defect-nucleation"
}
```

#### POST `/api/snapshots/batch` - 批量保存快照

**请求体：**
```json
{
  "simulation_id": 1,
  "snapshots": [
    { "strain": 0.05, "phase": "elastic", ... },
    { "strain": 0.10, "phase": "defect-nucleation", ... },
    { "strain": 0.15, "phase": "fracture", ... }
  ]
}
```

#### GET `/api/snapshots/:simulationId` - 获取模拟快照

返回指定模拟的所有快照，按时间排序。

## 数据库结构

### simulations 表

| 字段 | 类型 | 说明 |
|------|------|------|
| id | INTEGER | 主键 |
| temperature | REAL | 模拟温度 (K) |
| strain_rate | REAL | 拉伸速率 (nm/ps) |
| cnt_type | TEXT | 碳管类型 |
| max_stress | REAL | 最大应力 (GPa) |
| fracture_strain | REAL | 断裂应变 |
| has_stone_wales_defect | INTEGER | 是否含缺陷 |
| failure_mode | TEXT | 失效模式 |
| created_at | DATETIME | 创建时间 |

### defect_snapshots 表

| 字段 | 类型 | 说明 |
|------|------|------|
| id | INTEGER | 主键 |
| simulation_id | INTEGER | 外键 |
| snapshot_order | INTEGER | 快照序号 |
| strain | REAL | 当前应变 |
| stress | REAL | 当前应力 |
| atom_positions | TEXT | 原子位置JSON |
| defect_type | TEXT | 缺陷类型 |
| defect_severity | REAL | 缺陷严重度 (0-1) |
| snapshot_time | REAL | 模拟时间 (ps) |
| phase | TEXT | 模拟阶段 |

## 技术栈

### 前端
- **渲染**: Canvas 2D + 实例化纹理缓存 (类InstancedMesh)
- **力学**: AIREBO势 + 共轭梯度 + 速度Verlet
- **可视化**: 3D透视投影 + 深度排序

### 后端
- **运行时**: Node.js 18+
- **框架**: Express
- **数据库**: SQLite3

### 部署
- **容器化**: Docker + Docker Compose
- **数据持久化**: Volume挂载

## 性能优化

### 原子渲染优化
- ✅ 离屏Canvas预渲染原子纹理
- ✅ 批量投影计算（TypedArray）
- ✅ 按类型分组绘制（减少状态切换）
- ✅ 单层Path绘制所有同类键

### 数据库优化
- ✅ 批量快照插入（事务）
- ✅ 外键索引加速查询
- ✅ JSON字段压缩存储

## 开发与测试

```bash
# 运行单元测试
node test/advanced_mechanics_test.js

# 运行验证测试
node test/validation_tests.js

# 代码检查（如有配置）
npm run lint
```

## 引用与参考

1. Brenner et al. "A second-generation reactive empirical bond order (REBO) potential energy expression for hydrocarbons"
2. Stuart et al. "A reactive potential for hydrocarbons with intermolecular interactions" (AIREBO)
3. Yakobson et al. "Nanomechanics of carbon tubes: Instabilities beyond linear response"

## 许可证

MIT License
