const express = require('express');
const sqlite3 = require('sqlite3').verbose();
const cors = require('cors');
const path = require('path');
const fs = require('fs');

const app = express();
const PORT = process.env.PORT || 3000;

const dataDir = path.join(__dirname, 'data');
if (!fs.existsSync(dataDir)) {
  fs.mkdirSync(dataDir, { recursive: true });
}

const dbPath = process.env.NODE_ENV === 'production' 
  ? path.join(dataDir, 'cnt_simulations.db')
  : './cnt_simulations.db';

app.use(cors());
app.use(express.json());
app.use(express.static(path.join(__dirname, 'public')));

const db = new sqlite3.Database(dbPath);

db.serialize(() => {
  db.run(`CREATE TABLE IF NOT EXISTS simulations (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    temperature REAL,
    strain_rate REAL,
    cnt_type TEXT,
    max_stress REAL,
    fracture_strain REAL,
    has_stone_wales_defect INTEGER,
    failure_mode TEXT,
    created_at DATETIME DEFAULT CURRENT_TIMESTAMP
  )`);

  db.run(`CREATE TABLE IF NOT EXISTS defect_snapshots (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    simulation_id INTEGER,
    snapshot_order INTEGER,
    strain REAL,
    stress REAL,
    atom_positions TEXT,
    defect_type TEXT,
    defect_severity REAL,
    snapshot_time REAL,
    phase TEXT,
    FOREIGN KEY (simulation_id) REFERENCES simulations(id)
  )`);

  db.run(`PRAGMA table_info(defect_snapshots)`, (err, rows) => {
    const columns = rows.map(r => r.name);
    if (!columns.includes('snapshot_order')) {
      db.run(`ALTER TABLE defect_snapshots ADD COLUMN snapshot_order INTEGER`);
    }
    if (!columns.includes('defect_severity')) {
      db.run(`ALTER TABLE defect_snapshots ADD COLUMN defect_severity REAL`);
    }
    if (!columns.includes('phase')) {
      db.run(`ALTER TABLE defect_snapshots ADD COLUMN phase TEXT`);
    }
  });

  db.run(`PRAGMA table_info(simulations)`, (err, rows) => {
    const columns = rows.map(r => r.name);
    if (!columns.includes('cnt_type')) {
      db.run(`ALTER TABLE simulations ADD COLUMN cnt_type TEXT`);
    }
    if (!columns.includes('failure_mode')) {
      db.run(`ALTER TABLE simulations ADD COLUMN failure_mode TEXT`);
    }
  });
});

app.post('/api/simulations', (req, res) => {
  const { temperature, strain_rate, cnt_type, max_stress, fracture_strain, has_stone_wales_defect, failure_mode } = req.body;
  const stmt = db.prepare(`INSERT INTO simulations 
    (temperature, strain_rate, cnt_type, max_stress, fracture_strain, has_stone_wales_defect, failure_mode) 
    VALUES (?, ?, ?, ?, ?, ?, ?)`);
  
  stmt.run([temperature, strain_rate, cnt_type || 'armchair', max_stress, fracture_strain, has_stone_wales_defect ? 1 : 0, failure_mode || 'tensile'], function(err) {
    if (err) {
      res.status(500).json({ error: err.message });
      return;
    }
    res.json({ id: this.lastID });
  });
  stmt.finalize();
});

app.post('/api/snapshots', (req, res) => {
  const { simulation_id, snapshot_order, strain, stress, atom_positions, defect_type, defect_severity, snapshot_time, phase } = req.body;
  const stmt = db.prepare(`INSERT INTO defect_snapshots 
    (simulation_id, snapshot_order, strain, stress, atom_positions, defect_type, defect_severity, snapshot_time, phase) 
    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)`);
  
  stmt.run([
    simulation_id, 
    snapshot_order || 0,
    strain, 
    stress, 
    JSON.stringify(atom_positions), 
    defect_type || 'none', 
    defect_severity || 0,
    snapshot_time,
    phase || 'elastic'
  ], function(err) {
    if (err) {
      res.status(500).json({ error: err.message });
      return;
    }
    res.json({ id: this.lastID });
  });
  stmt.finalize();
});

app.post('/api/snapshots/batch', (req, res) => {
  const { simulation_id, snapshots } = req.body;
  
  if (!snapshots || snapshots.length === 0) {
    res.json({ count: 0 });
    return;
  }
  
  const stmt = db.prepare(`INSERT INTO defect_snapshots 
    (simulation_id, snapshot_order, strain, stress, atom_positions, defect_type, defect_severity, snapshot_time, phase) 
    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)`);
  
  let count = 0;
  db.serialize(() => {
    snapshots.forEach((snapshot, index) => {
      stmt.run([
        simulation_id,
        snapshot.snapshot_order || index,
        snapshot.strain,
        snapshot.stress,
        JSON.stringify(snapshot.atom_positions),
        snapshot.defect_type || snapshot.type || 'none',
        snapshot.defect_severity || 0,
        snapshot.snapshot_time || snapshot.time || 0,
        snapshot.phase || 'elastic'
      ], (err) => {
        if (!err) count++;
      });
    });
    
    stmt.finalize(() => {
      res.json({ count });
    });
  });
});

app.get('/api/simulations', (req, res) => {
  db.all(`SELECT * FROM simulations ORDER BY created_at DESC LIMIT 50`, (err, rows) => {
    if (err) {
      res.status(500).json({ error: err.message });
      return;
    }
    res.json(rows);
  });
});

app.get('/api/snapshots/:simulationId', (req, res) => {
  db.all(`SELECT * FROM defect_snapshots WHERE simulation_id = ? ORDER BY snapshot_time`, 
    [req.params.simulationId], (err, rows) => {
    if (err) {
      res.status(500).json({ error: err.message });
      return;
    }
    res.json(rows.map(row => ({
      ...row,
      atom_positions: JSON.parse(row.atom_positions)
    })));
  });
});

app.listen(PORT, () => {
  console.log(`Server running on http://localhost:${PORT}`);
});
