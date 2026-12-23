import React, { useState } from 'react';
import { Check, Copy, Download, X } from 'lucide-react';

interface Props {
  markdown: string;
  filename: string;
  onClose: () => void;
}

export const ReportModal: React.FC<Props> = ({ markdown, filename, onClose }) => {
  const [copied, setCopied] = useState(false);

  const handleCopy = async () => {
    await navigator.clipboard.writeText(markdown);
    setCopied(true);
    setTimeout(() => setCopied(false), 1800);
  };

  const handleDownload = () => {
    const blob = new Blob([markdown], { type: 'text/markdown;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = filename;
    a.click();
    URL.revokeObjectURL(url);
  };

  return (
    <div className="modal-backdrop" role="dialog" aria-modal="true" aria-label="Export molecular report" onClick={onClose}>
      <div className="modal" onClick={(e) => e.stopPropagation()}>
        <div className="panel-header">
          <h3 className="panel-title">Exportable Molecular Variant Report</h3>
          <div style={{ display: 'flex', gap: 6 }}>
            <button className="btn btn-sm" onClick={handleCopy}>
              {copied ? <Check size={13} /> : <Copy size={13} />} {copied ? 'Copied' : 'Copy'}
            </button>
            <button className="btn btn-sm btn-primary" onClick={handleDownload}>
              <Download size={13} /> Download .md
            </button>
            <button className="btn btn-sm btn-ghost" onClick={onClose} aria-label="Close">
              <X size={15} />
            </button>
          </div>
        </div>
        <div className="modal-body">
          <pre>{markdown}</pre>
        </div>
      </div>
    </div>
  );
};
