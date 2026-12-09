SET statement_timeout = '900s';
COPY (
  WITH cr AS (
    SELECT i.stay_id, COUNT(DISTINCT l.charttime) AS n_cr
    FROM mimiciv_icu.icustays i
    JOIN mimiciv_hosp.labevents l ON l.hadm_id = i.hadm_id
    WHERE l.itemid = 50912 AND l.valuenum BETWEEN 0.1 AND 30
      AND l.charttime BETWEEN i.intime AND i.outtime
    GROUP BY i.stay_id
  ),
  aki AS (
    SELECT stay_id,
           MAX(aki_stage) AS aki_stage,
           MAX(aki_stage_creat) AS aki_stage_creat,
           MAX(aki_stage_uo) AS aki_stage_uo,
           MAX(aki_stage_crrt) AS aki_stage_crrt
    FROM mimiciv_derived.kdigo_stages GROUP BY stay_id
  ),
  vent AS (
    SELECT stay_id, BOOL_OR(ventilation_status IN ('InvasiveVent','Tracheostomy','NonInvasiveVent','HFNC')) AS vent_any
    FROM mimiciv_derived.ventilation GROUP BY stay_id
  ),
  vaso AS (
    SELECT stay_id, BOOL_OR(COALESCE(dopamine,0)>0 OR COALESCE(epinephrine,0)>0 OR COALESCE(norepinephrine,0)>0
        OR COALESCE(phenylephrine,0)>0 OR COALESCE(vasopressin,0)>0 OR COALESCE(dobutamine,0)>0
        OR COALESCE(milrinone,0)>0) AS pressor_any
    FROM mimiciv_derived.vasoactive_agent GROUP BY stay_id
  )
  SELECT i.subject_id, i.hadm_id, i.stay_id,
         COALESCE(cr.n_cr,0)::int AS n_cr,
         COALESCE(aki.aki_stage,0)::int AS aki_stage,
         COALESCE(aki.aki_stage_creat,0)::int AS aki_stage_creat,
         COALESCE(aki.aki_stage_uo,0)::int AS aki_stage_uo,
         COALESCE(aki.aki_stage_crrt,0)::int AS aki_stage_crrt,
         COALESCE(vent.vent_any,false) AS vent_any,
         COALESCE(vaso.pressor_any,false) AS pressor_any,
         ROUND(i.los::numeric,2) AS los_days,
         a.hospital_expire_flag AS died
  FROM mimiciv_icu.icustays i
  JOIN mimiciv_hosp.admissions a ON a.hadm_id = i.hadm_id
  LEFT JOIN cr ON cr.stay_id = i.stay_id
  LEFT JOIN aki ON aki.stay_id = i.stay_id
  LEFT JOIN vent ON vent.stay_id = i.stay_id
  LEFT JOIN vaso ON vaso.stay_id = i.stay_id
) TO STDOUT WITH (FORMAT csv, HEADER true);
