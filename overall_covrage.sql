SELECT
  d.dataset_id,
  d.dataset_name,
  (
    SELECT GROUP_CONCAT(DISTINCT doi) FROM (
      SELECT pub.doi FROM formulations f
        JOIN publications pub ON f.publication_id = pub.publication_id
        WHERE f.source_dataset = d.dataset_id
      UNION
      SELECT pub.doi FROM experiments e
        JOIN publications pub ON e.publication_id = pub.publication_id
        WHERE e.source_dataset = d.dataset_id
    )
  ) AS doi,
  (SELECT COUNT(*) FROM lipids l WHERE l.source_dataset = d.dataset_id) AS n_lipids,
  (SELECT COUNT(*) FROM formulations f WHERE f.source_dataset = d.dataset_id) AS n_formulations,
  (SELECT COUNT(*) FROM physicochemical_measurements p WHERE p.source_dataset = d.dataset_id) AS n_phys_measurements,
  (SELECT COUNT(*) FROM experiments e WHERE e.source_dataset = d.dataset_id) AS n_experiments,
  (
    (SELECT COUNT(*) FROM lipids l WHERE l.source_dataset = d.dataset_id) +
    (SELECT COUNT(*) FROM formulations f WHERE f.source_dataset = d.dataset_id) +
    (SELECT COUNT(*) FROM physicochemical_measurements p WHERE p.source_dataset = d.dataset_id) +
    (SELECT COUNT(*) FROM experiments e WHERE e.source_dataset = d.dataset_id)
  ) AS n_total_entries
FROM source_datasets d
ORDER BY n_total_entries DESC;